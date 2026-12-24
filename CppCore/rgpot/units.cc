// MIT License
// Copyright 2023--present rgpot developers
//
// The unit expression parser in this file is derived from metatomic-torch
// (https://github.com/metatensor/metatomic), specifically PR #173 by
// Rohit Goswami. Original code is BSD-3-Clause licensed, copyright
// metatensor developers. Adapted for rgpot: removed torch/c10 dependency,
// using std::invalid_argument instead of C10_THROW_ERROR.

#include "rgpot/units.hpp"
#include "rgpot/units_table.hpp"

#include <cmath>
#include <locale>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <variant>
#include <vector>

namespace rgpot::units {

using namespace detail;

// ---- Lookup of a spelling ----

// Only ASCII letters change, so the bytes of a UTF-8 sequence stay as they are
// in every locale.
static std::string to_lower(std::string_view text) {
  std::string lower(text);
  for (char &ch : lower) {
    if (ch >= 'A' && ch <= 'Z')
      ch = static_cast<char>(ch - 'A' + 'a');
  }
  return lower;
}

static const UnitSpelling *find_spelling(const std::string &token) {
  const std::string lower = to_lower(token);
  for (const UnitSpelling &row : UNIT_SPELLINGS) {
    if (row.text == (row.letter_case == LetterCase::Any ? lower : token))
      return &row;
  }
  return nullptr;
}

/// Throws for a token without a row, and names the rows that differ from it in
/// the letter case only.
[[noreturn]] static void refuse_unit(const std::string &token) {
  const std::string lower = to_lower(token);
  std::string accepted;
  for (const UnitSpelling &row : UNIT_SPELLINGS) {
    if (to_lower(row.text) != lower)
      continue;
    accepted += accepted.empty() ? "'" : ", '";
    accepted += row.text;
    accepted += "'";
  }
  std::string message = "unknown unit '" + token + "'";
  if (!accepted.empty())
    message += "; the letter case matters, accepted: " + accepted;
  throw std::invalid_argument(message);
}

/// The value of @p token when all of it is a finite decimal number, such as
/// `2`, `-0.5` or `1e-10`. `2angstrom`, `0x10`, `inf` and `nan` are none. The
/// decimal sign is a point in every locale.
static std::optional<double> read_number(const std::string &token) {
  if (token.find_first_not_of("0123456789.+-eE") != std::string::npos)
    return std::nullopt;
  std::istringstream in(token);
  in.imbue(std::locale::classic());
  double value = 0.0;
  if (!(in >> value) || !std::isfinite(value) ||
      in.peek() != std::istringstream::traits_type::eof())
    return std::nullopt;
  return value;
}

// ---- Tokenizer ----

enum class TokenType { LParen, RParen, Mul, Div, Pow, Value };

struct Token {
  TokenType type;
  std::string value;

  int precedence() const {
    switch (type) {
    case TokenType::LParen:
    case TokenType::RParen:
      return 0;
    case TokenType::Mul:
    case TokenType::Div:
      return 10;
    case TokenType::Pow:
      return 20;
    default:
      return -1;
    }
  }

  std::string as_str() const {
    switch (type) {
    case TokenType::LParen:
      return "(";
    case TokenType::RParen:
      return ")";
    case TokenType::Mul:
      return "*";
    case TokenType::Div:
      return "/";
    case TokenType::Pow:
      return "^";
    case TokenType::Value:
      return value;
    }
    return "?";
  }
};

/// Splits at operators and at ASCII whitespace. Whitespace ends a token, so
/// `m s` is two units without an operator and no millisecond.
static std::vector<Token> tokenize(const std::string &unit) {
  std::vector<Token> tokens;
  std::string current;
  const auto finish = [&] {
    if (!current.empty()) {
      tokens.push_back({TokenType::Value, current});
      current.clear();
    }
  };
  for (const char ch : unit) {
    switch (ch) {
    case '*':
      finish();
      tokens.push_back({TokenType::Mul, "*"});
      break;
    case '/':
      finish();
      tokens.push_back({TokenType::Div, "/"});
      break;
    case '^':
      finish();
      tokens.push_back({TokenType::Pow, "^"});
      break;
    case '(':
      finish();
      tokens.push_back({TokenType::LParen, "("});
      break;
    case ')':
      finish();
      tokens.push_back({TokenType::RParen, ")"});
      break;
    case ' ':
    case '\t':
    case '\n':
    case '\r':
    case '\f':
    case '\v':
      finish();
      break;
    default:
      current += ch;
    }
  }
  finish();
  return tokens;
}

// ---- Shunting-Yard (infix -> RPN) ----

static std::vector<Token> shunting_yard(const std::vector<Token> &tokens) {
  std::vector<Token> output;
  std::vector<Token> operators;
  for (const auto &token : tokens) {
    switch (token.type) {
    case TokenType::Value:
      output.push_back(token);
      break;
    case TokenType::Mul:
    case TokenType::Div:
    case TokenType::Pow: {
      while (!operators.empty()) {
        const auto &top = operators.back();
        if (token.precedence() <= top.precedence()) {
          output.push_back(operators.back());
          operators.pop_back();
        } else {
          break;
        }
      }
      operators.push_back(token);
      break;
    }
    case TokenType::LParen:
      operators.push_back(token);
      break;
    case TokenType::RParen: {
      while (!operators.empty() && operators.back().type != TokenType::LParen) {
        output.push_back(operators.back());
        operators.pop_back();
      }
      if (operators.empty() || operators.back().type != TokenType::LParen) {
        throw std::invalid_argument(
            "unit expression has unbalanced parentheses");
      }
      operators.pop_back();
      break;
    }
    }
  }
  while (!operators.empty()) {
    if (operators.back().type == TokenType::LParen ||
        operators.back().type == TokenType::RParen) {
      throw std::invalid_argument("unit expression has unbalanced parentheses");
    }
    output.push_back(operators.back());
    operators.pop_back();
  }
  return output;
}

// ---- AST evaluator ----

struct UnitExpr;
using UnitExprPtr = std::unique_ptr<UnitExpr>;

struct UnitExpr {
  struct Val {
    UnitValue value;
    std::string name;
  };
  struct Mul {
    UnitExprPtr lhs;
    UnitExprPtr rhs;
  };
  struct Div {
    UnitExprPtr lhs;
    UnitExprPtr rhs;
  };
  struct Pow {
    UnitExprPtr base;
    UnitExprPtr exponent;
  };

  std::variant<Val, Mul, Div, Pow> data;

  std::string to_string() const {
    return std::visit(
        [](const auto &v) -> std::string {
          using T = std::decay_t<decltype(v)>;
          if constexpr (std::is_same_v<T, Val>) {
            return v.name;
          } else if constexpr (std::is_same_v<T, Mul>) {
            return "(" + v.lhs->to_string() + " * " + v.rhs->to_string() + ")";
          } else if constexpr (std::is_same_v<T, Div>) {
            return "(" + v.lhs->to_string() + " / " + v.rhs->to_string() + ")";
          } else if constexpr (std::is_same_v<T, Pow>) {
            return "(" + v.base->to_string() + " ^ " + v.exponent->to_string() +
                   ")";
          }
        },
        data);
  }

  UnitValue eval() const {
    return std::visit(
        [](const auto &v) -> UnitValue {
          using T = std::decay_t<decltype(v)>;
          if constexpr (std::is_same_v<T, Val>) {
            return v.value;
          } else if constexpr (std::is_same_v<T, Mul>) {
            auto l = v.lhs->eval();
            auto r = v.rhs->eval();
            double result_factor = l.factor * r.factor;
            if (!std::isfinite(result_factor)) {
              throw std::invalid_argument(
                  "unit conversion overflows: multiplication of '" +
                  v.lhs->to_string() + " * " + v.rhs->to_string() + "'");
            }
            return {result_factor, l.dim * r.dim};
          } else if constexpr (std::is_same_v<T, Div>) {
            auto l = v.lhs->eval();
            auto r = v.rhs->eval();
            double result_factor = l.factor / r.factor;
            if (!std::isfinite(result_factor)) {
              throw std::invalid_argument(
                  "unit conversion overflows: division of '" +
                  v.lhs->to_string() + " / " + v.rhs->to_string() + "'");
            }
            return {result_factor, l.dim / r.dim};
          } else if constexpr (std::is_same_v<T, Pow>) {
            auto b = v.base->eval();
            auto e = v.exponent->eval();
            if (e.dim != DIM_NONE) {
              throw std::invalid_argument(
                  "exponent must be dimensionless, got dimension " +
                  e.dim.to_string() + " for '" + v.exponent->to_string() + "'");
            }
            double result_factor = std::pow(b.factor, e.factor);
            if (!std::isfinite(result_factor)) {
              throw std::invalid_argument(
                  "unit conversion overflows: exponentiation of '" +
                  v.base->to_string() + " ^ " + v.exponent->to_string() + "'");
            }
            return {result_factor, b.dim.pow(e.factor)};
          }
        },
        data);
  }
};

static UnitExprPtr read_expr(std::vector<Token> &stream) {
  if (stream.empty()) {
    throw std::invalid_argument("malformed unit expression: missing a value");
  }
  auto token = stream.back();
  stream.pop_back();
  switch (token.type) {
  case TokenType::Value: {
    auto expr = std::make_unique<UnitExpr>();
    if (const UnitSpelling *row = find_spelling(token.value))
      expr->data = UnitExpr::Val{row->value, token.value};
    else if (const auto number = read_number(token.value))
      expr->data = UnitExpr::Val{{*number, DIM_NONE}, token.value};
    else
      refuse_unit(token.value);
    return expr;
  }
  case TokenType::Mul: {
    auto rhs = read_expr(stream);
    auto lhs = read_expr(stream);
    auto expr = std::make_unique<UnitExpr>();
    expr->data = UnitExpr::Mul{std::move(lhs), std::move(rhs)};
    return expr;
  }
  case TokenType::Div: {
    auto rhs = read_expr(stream);
    auto lhs = read_expr(stream);
    auto expr = std::make_unique<UnitExpr>();
    expr->data = UnitExpr::Div{std::move(lhs), std::move(rhs)};
    return expr;
  }
  case TokenType::Pow: {
    auto exponent = read_expr(stream);
    auto base = read_expr(stream);
    auto expr = std::make_unique<UnitExpr>();
    expr->data = UnitExpr::Pow{std::move(base), std::move(exponent)};
    return expr;
  }
  default:
    throw std::invalid_argument("unexpected symbol in unit expression: " +
                                token.as_str());
  }
}

static UnitValue parse_unit_expression(const std::string &unit) {
  if (unit.empty())
    return {1.0, DIM_NONE};
  auto tokens = tokenize(unit);
  if (tokens.empty())
    return {1.0, DIM_NONE};
  auto rpn = shunting_yard(tokens);
  auto ast = read_expr(rpn);
  if (!rpn.empty()) {
    std::string remaining;
    for (const auto &t : rpn) {
      if (!remaining.empty())
        remaining += " ";
      remaining += t.as_str();
    }
    throw std::invalid_argument("malformed unit expression: leftover input '" +
                                remaining + "'");
  }
  return ast->eval();
}

// ---- Quantity dimension map ----

static const auto QUANTITY_DIMS = std::unordered_map<std::string, Dimension>{
    {"length", DIM_LENGTH},           {"energy", DIM_ENERGY},
    {"force", {{1, -2, 1, 0, 0}}},    {"pressure", {{-1, -2, 1, 0, 0}}},
    {"momentum", {{1, -1, 1, 0, 0}}}, {"mass", DIM_MASS},
    {"velocity", {{1, -1, 0, 0, 0}}}, {"charge", DIM_CHARGE},
};

// ---- Public API ----

double unit_conversion_factor(const std::string &from_unit,
                              const std::string &to_unit) {
  if (from_unit.empty() || to_unit.empty())
    return 1.0;
  auto from = parse_unit_expression(from_unit);
  auto to = parse_unit_expression(to_unit);
  if (from.dim != to.dim) {
    throw std::invalid_argument("dimension mismatch: '" + from_unit +
                                "' has dimension " + from.dim.to_string() +
                                " but '" + to_unit + "' has dimension " +
                                to.dim.to_string());
  }
  const double factor = from.factor / to.factor;
  if (!std::isfinite(factor) || factor == 0.0) {
    throw std::invalid_argument("no finite conversion factor from '" +
                                from_unit + "' to '" + to_unit + "'");
  }
  return factor;
}

void validate_unit(const std::string &quantity, const std::string &unit) {
  if (quantity.empty() || unit.empty())
    return;
  auto parsed = parse_unit_expression(unit);
  auto it = QUANTITY_DIMS.find(quantity);
  if (it != QUANTITY_DIMS.end()) {
    if (parsed.dim != it->second) {
      throw std::invalid_argument(
          "unit '" + unit + "' has dimension " + parsed.dim.to_string() +
          " which is incompatible with quantity '" + quantity + "' (expected " +
          it->second.to_string() + ")");
    }
  }
}

} // namespace rgpot::units
