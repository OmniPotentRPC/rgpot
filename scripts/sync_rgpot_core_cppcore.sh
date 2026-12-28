#!/usr/bin/env bash
# MIT License
# Copyright 2023--present rgpot developers

set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
src_root="${repo_root}/CppCore/rgpot"
dst_root="${repo_root}/rgpot-core/cppcore-staging/rgpot"

if [[ "${1:-}" == "--dest" ]]; then
  if [[ "${2:-}" == "" ]]; then
    echo "--dest needs a path" >&2
    exit 1
  fi
  dst_root="${2}/rgpot"
fi

if [[ ! -d "${src_root}" ]]; then
  echo "missing source tree: ${src_root}" >&2
  exit 1
fi

files=(
  "Slices.cc"
  "Slices.hpp"
  "ForceStructs.hpp"
  "Locality.hpp"
  "PairEval.hpp"
  "ParamHash.hpp"
  "PerAtom.hpp"
  "Potential.hpp"
  "PotHelpers.cc"
  "PotHelpers.hpp"
  "Staged.hpp"
  "base_types.hpp"
  "pot_caps.hpp"
  "pot_types.hpp"
  "rgpot_api.h"
  "stress.hpp"
  "CalculatorGroup.hpp"
  "PotentialCache.hpp"
  "ThreadLocal.hpp"
  "engine/OpenAxes.hpp"
  "plugin/DynLib.hpp"
  "plugin/ImageDirectory.hpp"
  "EAMTable/EAMTableImages.cc"
  "EAMTable/EAMTablePot.cc"
  "EAMTable/EAMTablePot.hpp"
  "EAMTable/EAMTableTerms.hpp"
  "nlist/ClosedInput.hpp"
  "nlist/Coincident.hpp"
  "nlist/ImageBins.hpp"
  "nlist/ImageRows.hpp"
  "nlist/Linkcell.hpp"
  "nlist/LinkcellClient.cc"
  "nlist/LinkcellClient.hpp"
  "nlist/Minimage.hpp"
  "nlist/MinimageClient.cc"
  "nlist/MinimageDetail.hpp"
  "nlist/MinimageWrap.cc"
  "nlist/MinimumImage.cpp"
  "nlist/MinimumImage.hpp"
  "nlist/MultiImage.hpp"
  "nlist/NeighbourList.cc"
  "nlist/NeighbourList.hpp"
  "nlist/Neighbours.cc"
  "nlist/Neighbours.hpp"
  "nlist/ReducedCell.hpp"
  "nlist/detail/OrthorhombicCell.hpp"
  "nlist/rgpot_minimage.h"
  "nlist/rgpot_nlist.h"
  "simd/clones.hpp"
  "simd/eam_body.inc"
  "simd/exact_fma.hpp"
  "simd/exact_fma_hw.cc"
  "simd/exp.cc"
  "simd/exp.hpp"
  "simd/pair_loops.hpp"
  "simd/pods.hpp"
  "simd/reduce.hpp"
  "simd/sse_soft.hpp"
  "types/AtomMatrix.hpp"
)

rm -rf "${dst_root}"
mkdir -p "${dst_root}"

for file in "${files[@]}"; do
  mkdir -p "$(dirname "${dst_root}/${file}")"
  cp -a "${src_root}/${file}" "${dst_root}/${file}"
done

mkdir -p "${dst_root}"
cp -a "${repo_root}/include/rgpot/plugin.h" "${dst_root}/plugin.h"
cp -a "${repo_root}/include/rgpot/eindir_abi.hpp" "${dst_root}/eindir_abi.hpp"
vendor_root="$(dirname "${dst_root}")/third_party"
rm -rf "${vendor_root}"
mkdir -p "${vendor_root}/linkcell" "${vendor_root}/minimage"
cp -a "${repo_root}/third_party/linkcell/linkcell.h" "${vendor_root}/linkcell/linkcell.h"
cp -a "${repo_root}/third_party/minimage/minimage.h" "${vendor_root}/minimage/minimage.h"

echo "synced minimal EAM bridge closure ${src_root} -> ${dst_root}"
