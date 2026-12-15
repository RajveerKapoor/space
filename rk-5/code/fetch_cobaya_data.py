"""Fetch Cobaya BAO/SN data files one by one from raw.githubusercontent.com (GitHub archives are blocked here)."""
import os, re, sys, urllib.request
BASE = "/home/user/cosmo_packages/data"
RAW = "https://raw.githubusercontent.com/CobayaSampler/{repo}/master/{path}"


def get(repo, path):
    dst = os.path.join(BASE, repo, path)
    if os.path.exists(dst) and os.path.getsize(dst) > 0:
        return dst
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    with urllib.request.urlopen(RAW.format(repo=repo, path=path), timeout=120) as r:
        data = r.read()
    open(dst, "wb").write(data)
    print(f"  {repo}/{path}: {len(data)} bytes")
    return dst


def get_dataset(repo, cfg):
    p = get(repo, cfg)
    d = os.path.dirname(cfg)
    for line in open(p):
        m = re.match(r"\s*(\w+)\s*=\s*(\S+)", line)
        if m and re.search(r"\.(txt|dat|csv|cov|gz|npz|fits)$", m.group(2)):
            get(repo, os.path.join(d, m.group(2)))


if __name__ == "__main__":
    for f in ["desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt", "desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt"]:
        get("bao_data", f)
    for cfg in ["Pantheon/full_long.dataset", "PantheonPlus/full_long.dataset", "PantheonPlusSH0ES/full_long.dataset",
                "DESY5/config.dataset", "DES-Dovekie/config.dataset", "Union3/full_long.dataset"]:
        try:
            get_dataset("sn_data", cfg)
        except Exception as e:
            print("FAIL", cfg, e)
