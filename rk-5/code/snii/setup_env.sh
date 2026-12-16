#!/bin/bash
# Reproduce the SN II modelling environment at the absolute paths the code expects.
# Idempotent. Takes ~15-25 min (conda-lock solve-free install + LFS download).
set -euo pipefail
S=/tmp/claude-0/s/917648213917/scratchpad
mkdir -p $S/trd $S/mamba $S/osc
# 1. TARDIS main at the pinned commit
if [ ! -d $S/trd/tardis/.git ]; then
  git clone -q --filter=blob:none https://github.com/tardis-sn/tardis $S/trd/tardis
fi
git -C $S/trd/tardis checkout -q 416ddb32d777d569b21dbe8103d9a638356b95d5
# 2. micromamba env from TARDIS' conda lock (Python 3.14, numba 0.65.1)
if [ ! -x $S/mamba/tenv/bin/python ]; then
  (cd $S/mamba && curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba)
  MAMBA_ROOT_PREFIX=$S/mamba/root $S/mamba/bin/micromamba create -y -q -p $S/mamba/tenv -f $S/trd/tardis/conda-linux-64.lock
fi
$S/mamba/tenv/bin/pip install -q --no-deps -e $S/trd/tardis
$S/mamba/tenv/bin/pip install -q speclite==1.0.0
# 3. Vogl's atomic data from tardis-regression-data (Git LFS)
F=atom_data/christians_atomdata_converted_04Dec25.h5
if [ ! -f $S/trd/repo/$F ] || [ "$(sha256sum $S/trd/repo/$F | cut -c1-16)" != "93110973425f63cf" ]; then
  [ -d $S/trd/repo/.git ] || git clone -q --filter=blob:none --no-checkout https://github.com/tardis-sn/tardis-regression-data $S/trd/repo
  cd $S/trd/repo && git lfs install --local >/dev/null
  git checkout HEAD -- .gitattributes $F || true
  git lfs pull --include="$F"
fi
echo "93110973425f63cf68decf0a155ef4ccc8eb26527223033b087998833ec4d831  $S/trd/repo/$F" | sha256sum -c -
# 4. Vega (CALSPEC) and Open Supernova Catalog photometry
[ -f $S/osc/alpha_lyr.fits ] || curl -sL -o $S/osc/alpha_lyr.fits https://archive.stsci.edu/hlsps/reference-atlases/cdbs/current_calspec/alpha_lyr_stis_012.fits
for sn in SN2005cs:sne-2005-2009 SN1999em:sne-1990-1999; do
  n=${sn%%:*}; r=${sn##*:}
  [ -f $S/osc/$n.json ] || curl -sL -o $S/osc/$n.json https://raw.githubusercontent.com/astrocatalogs/$r/master/$n.json
done
$S/mamba/tenv/bin/python -c "import tardis, speclite; print('env OK', tardis.__file__)"
# inputs must be byte-identical to the ones used in the main session
echo "346adcd148acb5cc5fd96ce4cda9537ce0bec8e8ee2f16465a0dcca55e3af544  $S/osc/SN2005cs.json" | sha256sum -c -
echo "7201cd8566d53d384430c3d5fd2ae8d8122e9a7f765711748b49336f63237672  $S/osc/alpha_lyr.fits" | sha256sum -c -
