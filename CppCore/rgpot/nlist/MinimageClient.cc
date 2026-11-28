// MIT License
// Copyright 2023--present rgpot developers
//
// The C++ face of the minimage loader in MinimageWrap.cc.

#include "rgpot/nlist/Minimage.hpp"

#include "rgpot/nlist/MinimageDetail.hpp"

#include <stdexcept>
#include <string>

namespace rgpot::nlist {

void setMinimageLibrary(const std::string &path) {
  const char *loaded_from = nullptr;
  if (!detail::minimageSetPath(path.c_str(), &loaded_from)) {
    throw std::logic_error(std::string("rgpot: a minimage library is already loaded from ") +
                           loaded_from);
  }
}

std::string minimageStatus() {
  const bool ok = detail::minimageLoad();
  char text[20000];
  detail::minimageDescribe(text, sizeof text);
  if (ok) {
    return text;
  }
  throw std::runtime_error(
      std::string("rgpot: the minimum-image wrap needs the minimage library and none could be "
                  "used. Searched, in order:") +
      text + "\nSet " + kMinimageLibraryEnv +
      " to the path of libminimage, call rgpot::nlist::setMinimageLibrary, or install "
      "libminimage beside librgpot.");
}

bool minimageLoaded() noexcept { return detail::minimageIsLoaded(); }

} // namespace rgpot::nlist
