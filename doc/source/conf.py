# Sphinx configuration of the Tinker-HP user manual.
#
#   make html      HTML, every page (drafts carry a banner)
#   make pdf       PDF through LaTeX
#   make release   HTML without the draft pages (public builds)

import os
import sys

sys.path.insert(0, os.path.abspath("_ext"))

project = "Tinker-HP"
author = "The Tinker-HP developers"
copyright = "Sorbonne Université, Washington University in Saint Louis, University of Texas at Austin"
# joint release name of the CPU and GPU codes (e.g. 1.3), "latest" between releases
release = os.environ.get("THP_DOC_VERSION", "latest")
version = release

extensions = [
    "myst_parser",
    "sphinx_design",
    "sphinxcontrib.bibtex",
    "tinkerhp",
]

exclude_patterns = []
primary_domain = "thp"

# MyST: $...$ and $$...$$ (label) math, amsmath environments, ::: fences
myst_enable_extensions = ["dollarmath", "amsmath", "colon_fence", "deflist"]
myst_heading_anchors = 3

numfig = True
math_numfig = True
math_eqref_format = "Eq. ({number})"
# \kw{NAME}: a keyword name in an equation, smaller than the monospace
# font of MathJax (the LaTeX twin is in the preamble)
mathjax3_config = {"tex": {"macros": {"kw": [r"\style{font-size:80%}{\texttt{#1}}", 1]}}}

bibtex_bibfiles = ["references.bib"]
bibtex_reference_style = "author_year"
# alpha labels depend only on the entry, so a reference keeps the same label
# in the per-page lists and in the full bibliography, which repeats them
bibtex_default_style = "alpha"
suppress_warnings = ["bibtex.duplicate_citation"]

# -- HTML ---------------------------------------------------------------------

html_theme = "pydata_sphinx_theme"
html_title = f"Tinker-HP {release}"
html_static_path = ["_static"]
html_css_files = ["tinkerhp.css"]
html_theme_options = {
    "navbar_align": "left",
    "show_toc_level": 2,
    "navigation_with_keys": False,
    # a version switcher ("switcher" + "navbar_end") goes here once the
    # hosting of the public release versions is set up
}

# -- linkcheck ----------------------------------------------------------------

# DOIs are permanent, and the publishers answer robots with 403 Forbidden
linkcheck_ignore = [r"https://doi\.org/"]

# -- LaTeX / PDF --------------------------------------------------------------

latex_engine = "xelatex"
# no alternating row colours: Sphinx implements them through \everycr, which
# recurses with the array and colortbl of TeX Live 2026 ("TeX capacity
# exceeded" on the first table) and turns the messages that TeX Live 2025
# prints at each page break of a longtable into fatal errors
latex_table_style = ["booktabs"]
latex_documents = [
    ("index", "tinker-hp-manual.tex", "Tinker-HP User Manual", author, "manual"),
]
latex_elements = {
    "papersize": "a4paper",
    "preamble": r"""
\usepackage{amsmath,amssymb}
% keyword name in an equation (\kw of mathjax3_config)
\newcommand{\kw}[1]{\text{\footnotesize\ttfamily #1}}
% availability badges (classes of the inline nodes made by _ext/tinkerhp.py)
\newcommand{\DUrolethpbadge}[1]{\fbox{\sffamily\scriptsize #1}}
\newcommand{\DUrolethpno}[1]{\textcolor{gray}{#1}}
\newcommand{\DUrolethppartial}[1]{#1}
""",
}
