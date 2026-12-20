"""Optional read-only replication against four public source PDFs (PyMuPDF)."""
import hashlib
from pathlib import Path
import sys

if __package__:
    from . import gese_coupled as sites, gese_coupled_modes as modes
else:
    import gese_coupled as sites, gese_coupled_modes as modes

# Filenames chosen locally. The articles are not redistributed.
PAPERS = {
    "massobrio.pdf": (
        "https://www.lptmc.jussieu.fr/user/mmi/reprint/PRB2009b.pdf",
        "b4199b7c060f6456707c31567db56bdf2878be61cb3d03bc360837539d72aab0"),
    "prb13b.pdf": (
        "https://www.lptmc.jussieu.fr/user/mmi/reprint/PRB2013.pdf",
        "5f98c852faa0ab55c1f169863ccd1ae8d3c4d98fa535ad9a41d381eb87509913"),
    "bou4.pdf": (
        "https://purehost.bath.ac.uk/ws/files/140002426/Bouzid_2016_PRB_93_014202.pdf",
        "62d98bb857ad541969b9cb10fbea18eba8f872646efadecded736d715ed01650"),
    "highT.pdf": (
        "https://hal.science/hal-00676608v1/file/HighT_GeSe.pdf",
        "1bc586298a78b296159e3d8f7cb059ffb57c27773c683f605341a47bdf591953"),
}


def source(folder, name):
    import fitz
    path = folder / name
    if hashlib.sha256(path.read_bytes()).hexdigest() != PAPERS[name][1]:
        raise ValueError(f"source bytes differ: {name}")
    return fitz.open(path)


def check_sites(folder):
    with source(folder, "massobrio.pdf") as d:
        words = d[5].get_text("words")
        for i, val in enumerate(reversed(sites.SOURCE["M09-20"][2][2])):
            loc = [w[4] for w in words if 520 <= w[0] < 550 and
                   abs(w[1]-(259+13*i)) < 2]
            assert loc == [str(val), "1"], loc
    with source(folder, "prb13b.pdf") as d:
        words = d[8].get_text("words")
        for x, ys in ((10, [197,208,219]), (20, [273,284,295]), (25,[328,339,350])):
            data = sites.SOURCE[f"M13-{x}"][2]
            for n, y in enumerate(ys, 1):
                expected = {i: float(v) for i, v in enumerate(data[n]) if v}
                found = {}
                for a, b, _, _, val, *_ in words:
                    if abs(b-y) < 1 and 185 <= a < 298:
                        j = min(range(4), key=lambda i: abs([195,226,257,284][i]-a))
                        assert j not in found
                        found[j] = float(val)
                assert found == expected, (x, n, found)
    with source(folder, "bou4.pdf") as d:
        line = " ".join(d[9].get_text().split()).replace("ﬁ", "fi")
        a, b, c = sites.SOURCE["B16-20"][2][2]
        assert (f"AB configurations are predominant (∼{b}%) and the proportions of AA "
                f"and BB configurations are comparable at ∼{a}% and ∼{c}%") in line


def all_rows(folder):
    with source(folder, "highT.pdf") as d:
        a = d[21].get_text().split()
        a = a[a.index("0.930"):]
        b = d[22].get_text().split()
    assert len(a) == 37 * 13
    out = {}
    for j, (ge, name) in enumerate(((20, "GeSe4"), (25, "GeSe3"), (30, "Ge3Se7"))):
        k = b.index(name)
        assert int(b[k+2]) == modes.TG[ge]
        rows = {"RT": (b[k+3], b[k+4], "x")}
        for k in range(0, len(a), 13):
            y, g, eta = a[k+4+3*j:k+7+3*j]
            if "x" not in (y, g):
                rows[a[k]] = (y, g, eta)
        for t, wanted in modes.ROWS[ge].items():
            assert rows[t] == wanted, (ge, t, rows[t], wanted)
        out[ge] = rows
    return out


def main():
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    if len(sys.argv) == 1:
        for name, (url, sha) in PAPERS.items():
            print(name, url, sha)
        return
    folder = Path(sys.argv[1])
    check_sites(folder)
    data = all_rows(folder)
    print("Checked structure and selected resonance values. All paired rows:")
    modes.report(data)


if __name__ == "__main__":
    main()
