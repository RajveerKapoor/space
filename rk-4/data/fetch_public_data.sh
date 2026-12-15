#!/usr/bin/env bash
# Re-download the public third-party inputs that are too large to keep in git (and the rest, for checking).
# Run from rk-4/:  bash data/fetch_public_data.sh
set -euo pipefail
cd "$(dirname "$0")"
PP=https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/main
LFS=https://media.githubusercontent.com/media/PantheonPlusSH0ES/DataRelease/main
mkdir -p shoes sn bao
# SH0ES R22 linear system (Riess et al. 2022): y, L (small, also in git) and C (48 MB, git-LFS upstream)
curl -fsSL -o shoes/allc_shoes_ceph_topantheonwt6.0_112221.fits "$LFS/SH0ES_Data/allc_shoes_ceph_topantheonwt6.0_112221.fits"
curl -fsSL -o shoes/alll_shoes_ceph_topantheonwt6.0_112221.fits "$PP/SH0ES_Data/alll_shoes_ceph_topantheonwt6.0_112221.fits"
curl -fsSL -o shoes/ally_shoes_ceph_topantheonwt6.0_112221.fits "$PP/SH0ES_Data/ally_shoes_ceph_topantheonwt6.0_112221.fits"
curl -fsSL -o shoes/lstsq_results.txt "$PP/SH0ES_Data/lstsq_results.txt"
# Pantheon+ distances and STAT+SYS covariance (33 MB)
curl -fsSL -o sn/Pantheon+SH0ES.dat "$PP/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/Pantheon%2BSH0ES.dat"
curl -fsSL -o sn/Pantheon+SH0ES_STAT+SYS.cov "$PP/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/Pantheon%2BSH0ES_STAT%2BSYS.cov"
# DESI DR2 BAO (Gaussian compression, as distributed with Cobaya)
for f in desi_gaussian_bao_ALL_GCcomb_mean.txt desi_gaussian_bao_ALL_GCcomb_cov.txt; do
  curl -fsSL -o "bao/$f" "https://raw.githubusercontent.com/CobayaSampler/bao_data/master/desi_bao_dr2/$f"
done
sha256sum shoes/* sn/* bao/*
