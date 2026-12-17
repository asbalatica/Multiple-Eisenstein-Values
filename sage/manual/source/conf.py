"""Sphinx configuration for the MultiEisenstein reference manual."""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE)]

import mev

project = "MultiEisenstein"
version = release = mev.__version__
extensions = ["sphinx.ext.mathjax", "sphinx.ext.viewcode", "sphinx_inline_tabs",
              "sphinx_copybutton", "examples"]
templates_path = ["_templates"]
html_static_path = ["_static"]
html_css_files = ["manual.css"]
html_theme = "furo"
html_title = f"{project} {version} Reference Manual"
html_short_title = project
html_show_copyright = False
# Search using only searchindex.js, also when opening index.html from disk.
html_show_search_summary = False
html_favicon = "_static/lambda.svg"
html_theme_options = {
    "light_css_variables": {
        "color-brand-primary": "#0f0fff",
        "color-brand-content": "#0f0fff",
    },
    "dark_css_variables": {
        "color-brand-primary": "#94bfff",
        "color-brand-content": "#94bfff",
    },
}
add_module_names = False
toc_object_entries_show_parents = "hide"
pygments_style = "default"
pygments_dark_style = "monokai"
copybutton_prompt_text = r"^(?:sage: |>>> )"
copybutton_prompt_is_regexp = True
copybutton_only_copy_prompt_lines = True
mathjax_path = "mathjax/tex-svg.js"
mathjax3_config = {
    "options": {"enableMenu": False},
    "svg": {"fontCache": "local"},
}
viewcode_follow_imported_members = True

latex_documents = [
    ("index", "MultiEisenstein-reference.tex", "MultiEisenstein Reference Manual", "", "manual")
]
latex_elements = {
    "papersize": "a4paper",
    "extraclassoptions": "oneside,openany",
    "fncychap": "",
    "fvset": r"\fvset{fontsize=\small}",
    "fontpkg": r"""
\usepackage{lmodern}
\usepackage[scale=0.94]{tgheros}
""",
    "sphinxsetup": (
        "hmargin=23mm,vmargin=24mm,TitleColor={RGB}{25,47,78},"
        "InnerLinkColor={RGB}{33,76,166},OuterLinkColor={RGB}{33,76,166},"
        "VerbatimColor={RGB}{244,247,252},verbatimborder=0pt"
    ),
    "preamble": r"""
\usepackage{microtype}
\DeclareUnicodeCharacter{03B6}{\ensuremath{\zeta}}
\sphinxverbatimwithminipagetrue
% Keep a heading with its first signature, and leave room for its description.
\renewcommand{\bottomtitlespace}{12\baselineskip}
\AddToHook{env/fulllineitems/before}{\Needspace{8\baselineskip}}
\setlength{\sphinxsignaturesep}{2pt}
% Use black for Sage output in print.
\expandafter\let\csname PYG@tok@go\endcsname\relax
\renewcommand{\sphinxcrossref}[1]{#1}
\expandafter\def\csname DUrolekeyword-only-separator\endcsname#1{\texttt{*}}
\titleformat{\chapter}{\sffamily\bfseries\huge\color{TitleColor}}{\thechapter}{0.6em}{}
\titlespacing*{\chapter}{0pt}{0pt}{16pt}
\setcounter{tocdepth}{1}
\AddToHook{env/sphinxtheindex/begin}{\raggedright}
\setlength{\emergencystretch}{2em}
\raggedbottom
""",
    # The first example shares the title page. The contents follow it in index.rst.
    "maketitle": r"""
\hypersetup{pdftitle={MultiEisenstein Reference Manual},pdfsubject={Multiple Eisenstein values in SageMath}}
\pagenumbering{Roman}\thispagestyle{empty}
\vspace*{20mm}
{\sffamily\color{InnerLinkColor}\large SageMath\hfill Version \version\par}
{\color{InnerLinkColor}\rule{\linewidth}{1.1pt}\par}
\vspace{8mm}
{\sffamily\bfseries\color{TitleColor}\fontsize{36}{42}\selectfont MultiEisenstein\par}
{\sffamily\color{TitleColor}\huge Reference Manual\par}
\vspace{18mm}
""",
    "tableofcontents": "",
}


def follow_reexports(app, module, name):
    # Keep links for Sage's own classes in the native reference manual.
    if module == "mev" and name:
        obj = getattr(mev, name.split(".")[0], None)
        if getattr(obj, "__module__", "").startswith("sage."):
            return "mev"


def source_backlinks(app, pagename, template, context, doctree):
    # viewcode assumes a single import path per source file. Some objects
    # are exported as mev.Name while others live only in their submodule.
    if not pagename.startswith("_modules/mev/"):
        return
    module = pagename.removeprefix("_modules/").replace("/", ".")
    objects = app.env.get_domain("py").objects

    def target(match):
        name = match[1]
        if name in objects:
            return match[0]
        suffix = name.removeprefix(module + ".").removeprefix("mev.")
        for prefix in ("mev", module):
            entry = objects.get(f"{prefix}.{suffix}")
            if entry:
                return "#" + entry.node_id
        return match[0]

    context["body"] = re.sub(r'#(mev\.[\w.]+)(?=")', target, context["body"])


def setup(app):
    app.connect("viewcode-follow-imported", follow_reexports)
    app.connect("html-page-context", source_backlinks)
