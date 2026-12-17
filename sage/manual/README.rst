MultiEisenstein reference manual
================================

Read the `PDF manual <MultiEisenstein-reference.pdf>`_ or open
``html/index.html`` in a browser. Both editions work offline without
SageMath. The PDF shows each example once at the Sage prompt. The HTML
edition has separate Sage and Python tabs, search and links to the source.
To share the HTML edition, keep the entire ``html`` directory together or
build the ZIP archive below.

Rebuilding
----------

Activate a Python environment with SageMath. From the directory containing
this file and ``build.py``, run the following commands on Linux or WSL.

.. code-block:: sh

   python -m venv --system-site-packages "$HOME/.cache/multieisenstein-docs"
   "$HOME/.cache/multieisenstein-docs/bin/python" -m pip install -r requirements.txt
   "$HOME/.cache/multieisenstein-docs/bin/python" build.py --zip

Omit ``--zip`` to rebuild the HTML alone. To generate
``MultiEisenstein-reference.pdf``, install GNU Make, latexmk and a TeX Live
distribution with pdfLaTeX, MakeIndex and the recommended and extra LaTeX
packages and fonts. Then run

.. code-block:: sh

   "$HOME/.cache/multieisenstein-docs/bin/python" build.py --pdf

The build was checked with SageMath 10.9 and Python 3.12. Sphinx uses
the local checkout and its data tables. MathJax 3.2.2 and its license
are reused from ``html/_static/mathjax``. If missing, the build downloads
the two files from jsDelivr and checks their SHA-256 digests.

Editing examples
----------------

The text is in ``source/*.rst``. Add a page to the relevant toctree in
``source/index.rst``. The local ``.. sage::`` directive executes trusted
example code while building. Give one complete statement per line,
including the imports. Each block receives a fresh namespace. The
extension uses Sage's preparser for the Sage tab and ordinary Python
with ``sage.all`` for the Python tab. It captures both outputs and
fails the build if they differ.

Run ``build.py`` after editing the package or its examples. The
builder treats Sphinx warnings as errors and copies the generated pages
to ``html`` only after a successful build.
