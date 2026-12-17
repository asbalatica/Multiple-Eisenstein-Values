"""Build the offline reference manual with a Python environment containing Sage."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from shutil import copyfile, copytree
from tempfile import TemporaryDirectory
from urllib.request import urlopen
from zipfile import ZIP_DEFLATED, ZipFile

from sphinx.cmd.build import main

DOCS = Path(__file__).resolve().parent
HTML = DOCS / "html"
MATHJAX = "https://cdn.jsdelivr.net/npm/mathjax@3.2.2/"
ASSETS = {
    "es5/tex-svg.js": "d4295dc33744836935c1399feece5159577b34c5c8ffb9f1c6324cd82e03a882",
    "LICENSE": "cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30",
}


def mathjax():
    """Keep the single-file SVG renderer with the manual, including its license."""
    for path, digest in ASSETS.items():
        dest = HTML / "_static" / "mathjax" / Path(path).name
        if dest.exists() and sha256(dest.read_bytes()).hexdigest() == digest:
            continue
        with urlopen(MATHJAX + path, timeout=60) as response:
            content = response.read()
        if sha256(content).hexdigest() != digest:
            raise ValueError(f"Unexpected MathJax file at {path}")
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(content)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pdf", action="store_true", help="build the PDF manual instead of HTML")
    parser.add_argument("--zip", action="store_true", help="also package the offline HTML manual")
    args = parser.parse_args()
    if args.pdf:
        with TemporaryDirectory(prefix="mev-pdf-") as tmp:
            status = main(["-M", "latexpdf", str(DOCS / "source"), tmp, "-n", "-W", "-q"])
            if status:
                raise SystemExit(status)
            pdf = DOCS / "MultiEisenstein-reference.pdf"
            copyfile(Path(tmp) / "latex" / pdf.name, pdf)
            print(f"Open {pdf}")
        if not args.zip:
            raise SystemExit(0)
    mathjax()
    with TemporaryDirectory(prefix="mev-doctrees-") as tmp:
        # Generate source views afresh as their navigation depends on the entire tree.
        target = Path(tmp) / "html"
        status = main(["-b", "html", "-d", str(Path(tmp) / "doctrees"),
                       "-n", "-W", "--keep-going", str(DOCS / "source"), str(target)])
        if status == 0:
            copytree(target, HTML, dirs_exist_ok=True)
            print(f"Open {HTML / 'index.html'}")
            if args.zip:
                # Package only this build, even if a previous build had additional pages.
                bundle = DOCS / "MultiEisenstein-reference.zip"
                with ZipFile(bundle, "w", ZIP_DEFLATED, compresslevel=9) as archive:
                    for file in sorted(target.rglob("*")):
                        if file.is_file():
                            archive.write(file, file.relative_to(target))
                    for path in ASSETS:
                        file = HTML / "_static" / "mathjax" / Path(path).name
                        archive.write(file, file.relative_to(HTML))
                print(f"Packaged {bundle}")
        raise SystemExit(status)
