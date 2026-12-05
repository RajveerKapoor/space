"""Build an arXiv-ready source tarball from a LaTeX wrapper: flatten every \\input{...} into one .tex file and copy
the figures it includes. The bibliography is inline (thebibliography), so no .bib/.bbl is needed.

A wrapper that sets \\<name>false has every \\if<name> ... \\fi block removed from the flattened source, so text that
belongs only to the other version (here the OGLE draft) never reaches the public source.

Usage: python make_arxiv.py MAIN.tex OUT.tar.gz   (run from the directory that holds MAIN.tex)
"""
import re, sys, tarfile, io
from pathlib import Path


def flatten(path, seen=()):
    text = Path(path).read_text()

    def repl(m):
        name = m.group(1)
        f = Path(name if name.endswith(".tex") else name + ".tex")
        return flatten(f, seen + (str(f),)) if f.exists() else m.group(0)
    return re.sub(r"\\input\{([^}]+)\}", repl, text)


def main():
    main_tex, out = sys.argv[1], sys.argv[2]
    flat = flatten(main_tex)
    for name in re.findall(r"\\(\w+)false\b", flat):
        flat = re.sub(r"\\newif\\if" + name + r"\b\n?|\\" + name + r"false\b\n?", "", flat)   # declaration first
        flat = re.sub(r"\\if" + name + r"\b.*?\\fi\b\n?", "", flat, flags=re.S)
        assert "if" + name not in flat, name
    # \vtag-style macros in figure paths are expanded by looking for the defined value
    tags = dict(re.findall(r"\\newcommand\{\\(\w+)\}\{([^{}]*)\}", flat))
    figs = []
    for g in re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", flat):
        p = re.sub(r"\\(\w+)", lambda m: tags.get(m.group(1), m.group(0)), g)
        figs.append(p)
    stem = Path(main_tex).stem
    with tarfile.open(out, "w:gz") as tar:
        data = flat.encode()
        ti = tarfile.TarInfo(f"{stem}.tex"); ti.size = len(data); tar.addfile(ti, io.BytesIO(data))
        for f in figs:
            tar.add(f, arcname=f)
    print(out, "with", stem + ".tex and", len(figs), "figures:", ", ".join(figs))


if __name__ == "__main__":
    main()
