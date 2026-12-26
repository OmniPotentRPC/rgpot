#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// Bit goldens of the CBE engine, in the engine's units (Angstrom, eV,
// eV/Angstrom per Angstrom^k). The inputs are the Bohr geometry and direction
// of the potlibc ch52008 jet goldens, scaled to Angstrom; every output is the
// exact double ch52008 of potlibc 0.3.0 returns through CBEPot's unit conversion
// on x86-64 Linux with glibc libm. The forces and derivatives of older potlibc
// versions are smaller by a factor of 1 + 2.06e-6 and do not pass. The bit comparison is compiled in only when meson
// sees that host; other hosts keep a tolerance check. kSaddle is the saddle
// point of the H + CH4 surface,
// kDisplaced a geometry 0.05 Bohr away along a fixed pattern. Each Jet array
// holds the derivative orders 1, 2 and 3 in blocks of 18 values. A kernel
// evaluation costs the same number of forward-mode operations at every
// geometry.

#include <array>

namespace cbe_goldens {

// kSaddle
const std::array<double, 18> kSaddlePositions = {
    0x1.53be527a5b7bp+0, 0x1.9c5dfabfe6a6ap+0,
    0x1.60c1a918d431dp+0, 0x1.2cc4c032dab7dp-1,
    0x1.70d7fa3d9520ep-1, 0x1.37342f358371fp-1,
    0x1.e1648fdf0392fp-8, 0x1.c4370abac57fdp-4,
    0x1.4ceb0c5d218d9p+0, 0x1.4d69ce799ee69p+0,
    0x1.ff3ceac371c5ep-4, 0x1.475308411b06ap-5,
    -0x1.a2fc6f9a90073p-5, 0x1.51d20478b9b54p+0,
    -0x1.534600ba5ae2bp-5, 0x1.ca9ca0ac24cb3p+0,
    0x1.15ba90cb7ecf8p+1, 0x1.dc84b2b41fe8cp+0,
};
const std::array<double, 18> kSaddleDirection = {
    0x1.02d670b01700ep-1, -0x1.fa526fd63d62ep-8,
    -0x1.0711f6ed96d1dp-2, -0x1.09a94a56628c9p-2,
    0x1.80031e3bdb1f7p-3, 0x1.d71b5e45fdec9p-3,
    -0x1.07f1327f5734cp-3, -0x1.0edb0651d6334p-2,
    -0x1.3bafaa71a7accp-4, 0x1.c943f41477c75p-2,
    0x1.927aa23d1d40ep-3, -0x1.e3e154df91b59p-4,
    -0x1.09f54d6b080cdp-1, -0x1.55124f772079bp-6,
    0x1.fd1b7c63419fbp-3, 0x1.3b015413360d9p-2,
    -0x1.5494906967e8p-3, -0x1.f137018644e49p-3,
};
const double kSaddleEnergy = 0x1.4d193000e0f8ap-1;
const std::array<double, 18> kSaddleForce = {
    0x1.2d9e8b2d614e7p-33, 0x1.ae2c458bf4dbap-32,
    0x1.7169f8be0f319p-35, -0x1.8e4b674ace6f7p-32,
    -0x1.2eda0c0e2ea63p-30, 0x1.54627a1a9349cp-32,
    -0x1.463ad8118f8c4p-34, 0x1.aa5ee95925687p-35,
    -0x1.818713d32766fp-32, -0x1.841f2ba9a31bp-34,
    0x1.b2846d1e450c8p-33, -0x1.edde25b38708bp-34,
    0x1.4b2998cab1a73p-32, 0x1.04509634cae11p-32,
    0x1.43ae8a5485e42p-33, 0x1.7ba300cd2e744p-34,
    0x1.f4baf3ce03b71p-33, -0x1.3b43dac39a6d3p-35,
};
const std::array<double, 18> kSaddleHvp = {
    0x1.343485b6a04dep+1, -0x1.664a9fa659e5bp-2,
    -0x1.5700344315338p+0, -0x1.b94228e2c74ap+3,
    0x1.9df798905c645p+3, 0x1.ba9bb7489f525p+3,
    -0x1.9f73a991c8dfp-1, -0x1.9eddd3658d60ep-2,
    -0x1.6f260239ddd4cp+0, 0x1.e0ba873d2a3dfp+3,
    -0x1.5a09c3cbc5a14p+3, -0x1.3b8d2b20543bbp+3,
    -0x1.6d972430a1c46p+0, -0x1.ca30f80f9f5f7p-4,
    -0x1.430a1506248f5p-2, -0x1.66db0546d20acp+0,
    -0x1.418179e0c250dp+0, -0x1.c3174b07b90dep-1,
};
const std::array<double, 54> kSaddleJet = {
    0x1.343485b6a04dep+1, -0x1.664a9fa659e5bp-2,
    -0x1.5700344315338p+0, -0x1.b94228e2c74ap+3,
    0x1.9df798905c645p+3, 0x1.ba9bb7489f525p+3,
    -0x1.9f73a991c8dfp-1, -0x1.9eddd3658d60ep-2,
    -0x1.6f260239ddd4cp+0, 0x1.e0ba873d2a3dfp+3,
    -0x1.5a09c3cbc5a14p+3, -0x1.3b8d2b20543bbp+3,
    -0x1.6d972430a1c46p+0, -0x1.ca30f80f9f5f7p-4,
    -0x1.430a1506248f5p-2, -0x1.66db0546d20acp+0,
    -0x1.418179e0c250dp+0, -0x1.c3174b07b90dep-1,
    -0x1.487d8efec9ac8p+3, -0x1.310ef621b13c4p+2,
    -0x1.74adfcde057adp+1, 0x1.ab2233ee53883p+5,
    -0x1.74012caa79d11p+5, -0x1.39f27c8febdb4p+5,
    -0x1.3555e4f3dc2eap+2, -0x1.8475ff4be46dcp+1,
    0x1.6958983f602fbp+2, -0x1.3189f1e73da04p+5,
    0x1.9000e235b161ep+5, 0x1.12e3c148f959p+5,
    -0x1.a95073d75dd9fp+1, 0x1.163cbcd472e1ap-1,
    -0x1.25361d87ce34fp-1, 0x1.9c6e5948de621p+1,
    0x1.e10963a6b1257p+1, 0x1.5c36083060c8bp+1,
    0x1.96133e41efc4bp-1, 0x1.fc0430f9b26b1p+3,
    0x1.6cd72b49b4c91p+4, -0x1.0c4927f026121p+4,
    0x1.41a822391e8cdp+7, 0x1.366ff2dc8e05ep+5,
    0x1.68d6b9027e016p+2, -0x1.263f5008ea80bp+3,
    0x1.265dfc2bc0c7fp+1, 0x1.43c7c94ebe14ep+3,
    -0x1.3bfb628a4ff3dp+7, -0x1.d9105372879f2p+5,
    0x1.97987d1d3bbd7p+2, -0x1.112bf32206fe2p+1,
    -0x1.5b1c4d3869d5dp-2, -0x1.899c90c4db997p+2,
    -0x1.d88bbe2a5f796p+2, -0x1.1bd6e1b9601afp+2,
};
const long long kSaddleOperations = 17172;
const double kSaddleScale = 0x1.41a822391e8cdp+7;
const double kSaddleOrderOneScale = 0x1.e0ba873d2a3dfp+3;
// kDisplaced
const std::array<double, 18> kDisplacedPositions = {
    0x1.5971708332988p+0, 0x1.a31588ba2f879p+0,
    0x1.6554eb44a1f11p+0, 0x1.2d54f402e2203p-1,
    0x1.688e0b70a85d5p-1, 0x1.29f618343ecc5p-1,
    -0x1.06a191b5f844ep-6, 0x1.9bb2291a429dfp-4,
    0x1.4f07437337476p+0, 0x1.532c7868c8c64p+0,
    0x1.353ae605c8f81p-3, 0x1.d706094184ce3p-5,
    -0x1.9d9db0de663d3p-5, 0x1.4d9623d93b8eap+0,
    -0x1.13f2384de7c8dp-4, 0x1.c4ae962ee641fp+0,
    0x1.1483faba4b6cfp+1, 0x1.debc8a93faa79p+0,
};
const std::array<double, 18> kDisplacedDirection = {
    0x1.02d670b01700ep-1, -0x1.fa526fd63d62ep-8,
    -0x1.0711f6ed96d1dp-2, -0x1.09a94a56628c9p-2,
    0x1.80031e3bdb1f7p-3, 0x1.d71b5e45fdec9p-3,
    -0x1.07f1327f5734cp-3, -0x1.0edb0651d6334p-2,
    -0x1.3bafaa71a7accp-4, 0x1.c943f41477c75p-2,
    0x1.927aa23d1d40ep-3, -0x1.e3e154df91b59p-4,
    -0x1.09f54d6b080cdp-1, -0x1.55124f772079bp-6,
    0x1.fd1b7c63419fbp-3, 0x1.3b015413360d9p-2,
    -0x1.5494906967e8p-3, -0x1.f137018644e49p-3,
};
const double kDisplacedEnergy = 0x1.59a847f6191dap-1;
const std::array<double, 18> kDisplacedForce = {
    0x1.9a0f86d074b73p-4, 0x1.a54326c95c493p-3,
    0x1.652c2e191749fp-3, -0x1.84ec0be17204fp+0,
    -0x1.6bebd49b4781dp-4, 0x1.eb900f7a270cap-1,
    0x1.32148d8f7b989p-1, 0x1.b559257cbf87p-2,
    -0x1.51e6f0dd1b4f9p-1, 0x1.556712a1e6985p-1,
    -0x1.5a7d237a4285dp-1, -0x1.175655dbb51dfp-1,
    0x1.8471bce7f712ep-5, 0x1.39fa7df57c46fp-8,
    -0x1.0c6b78a61877ep-5, 0x1.b69b57479e879p-4,
    0x1.06253284269dep-3, 0x1.a9471a1628a2fp-4,
};
const std::array<double, 18> kDisplacedHvp = {
    0x1.44b948592edc4p+1, 0x1.a3b49d22fb69fp-1,
    0x1.e3df8c969899dp-6, -0x1.14d790c28435bp+4,
    0x1.e6c73f7e63a01p+3, 0x1.eee527f1497e6p+3,
    -0x1.a59e1bef35bf5p-2, -0x1.1726f49eed009p-1,
    -0x1.bb794747eed1ep+0, 0x1.283ddf873cf4ap+4,
    -0x1.a78b75eb7c814p+3, -0x1.7745a1a3ab0dp+3,
    -0x1.4e801636c55b1p+0, -0x1.ec80b4b42b798p-4,
    -0x1.186efeca9e83cp-2, -0x1.03f7efe5ab6d3p+1,
    -0x1.10ae8ac6feba6p+1, -0x1.c2f6a9a4b77a4p+0,
};
const std::array<double, 54> kDisplacedJet = {
    0x1.44b948592edc4p+1, 0x1.a3b49d22fb69fp-1,
    0x1.e3df8c969899dp-6, -0x1.14d790c28435bp+4,
    0x1.e6c73f7e63a01p+3, 0x1.eee527f1497e6p+3,
    -0x1.a59e1bef35bf5p-2, -0x1.1726f49eed009p-1,
    -0x1.bb794747eed1ep+0, 0x1.283ddf873cf4ap+4,
    -0x1.a78b75eb7c814p+3, -0x1.7745a1a3ab0dp+3,
    -0x1.4e801636c55b1p+0, -0x1.ec80b4b42b798p-4,
    -0x1.186efeca9e83cp-2, -0x1.03f7efe5ab6d3p+1,
    -0x1.10ae8ac6feba6p+1, -0x1.c2f6a9a4b77a4p+0,
    -0x1.f785f4337499p+2, -0x1.73117224f1d5ap+1,
    -0x1.bc8866b30148cp-1, 0x1.f1a4dac6e8f9cp+5,
    -0x1.ceea81ef46f59p+5, -0x1.5d593709bf005p+5,
    -0x1.f094117512fa3p+1, -0x1.09217cc5b0b06p+1,
    0x1.2a64a73ab0b68p+2, -0x1.89e2270f92aadp+5,
    0x1.dccf825c57389p+5, 0x1.3da2e99aa79ep+5,
    -0x1.bce43c549a102p+1, 0x1.d9a40c8019b91p-1,
    -0x1.854049368cd77p-1, 0x1.2058fabb31496p+1,
    0x1.2779e4f997e46p+1, 0x1.dc36d1d9e0f68p-1,
    0x1.749bfca2859a7p+1, 0x1.0029217b95dcdp+4,
    0x1.63acd7007789p+4, -0x1.3df2b9519fcbp+5,
    0x1.8ddb4650b31ebp+7, 0x1.a60d55c638adcp+5,
    0x1.c21034a98820bp+1, -0x1.d3a168a5ba98fp+2,
    0x1.abbe62f6ca657p+1, 0x1.05274085d0428p+5,
    -0x1.89df56197d73bp+7, -0x1.203a623af7e4ap+6,
    0x1.80ec7a21e8075p+2, -0x1.93acb7c11b4e7p+1,
    0x1.d221e71b44003p-3, -0x1.55e6cc6972a27p+2,
    -0x1.e2aac84ec4975p+2, -0x1.9fe82738649e7p+2,
};
const long long kDisplacedOperations = 17172;
const double kDisplacedScale = 0x1.8ddb4650b31ebp+7;
const double kDisplacedOrderOneScale = 0x1.283ddf873cf4ap+4;

} // namespace cbe_goldens
