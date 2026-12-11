"""Sphinx configuration for the cellid documentation (Read the Docs).

The C reference comes from Doxygen's XML (run `doxygen Doxyfile` first, or
`make site`), read by Breathe. The full Doxygen HTML manual is published
too, under /doxygen/.
"""

import os
from pathlib import Path

DOCS = Path(__file__).parent

project = "cellid"
version = "1.5"
release = "1.5.1"
author = "pyCellID developers"
copyright = "Cell-ID: Andrew Gordon and contributors (LGPL-2.1); docs: pyCellID developers"

extensions = ["myst_parser", "breathe"]
source_suffix = {".md": "markdown"}
myst_enable_extensions = ["colon_fence", "deflist"]
myst_heading_anchors = 3

exclude_patterns = ["_build", "build", "_extra", "Thumbs.db", ".DS_Store"]

# C reference from Doxygen's XML
breathe_projects = {"cellid": str(DOCS / "build" / "xml")}
breathe_default_project = "cellid"
breathe_domain_by_extension = {"c": "c", "h": "c"}

# The full Doxygen manual, copied to _extra/doxygen by `make site` or Read the Docs
html_extra_path = ["_extra"] if (DOCS / "_extra").exists() else []

# Translations: the user guide also in Spanish (docs/locale/es, see
# `make translations`). Read the Docs builds it as a translation project
# and tells the language in READTHEDOCS_LANGUAGE; `make site-es` passes
# `-D language=es`.
language = os.environ.get("READTHEDOCS_LANGUAGE", "en")
locale_dirs = ["locale"]
gettext_compact = False
gettext_location = False

html_theme = "sphinx_rtd_theme"
html_title = "cellid"
html_theme_options = {"navigation_depth": 3}

# Doxygen documents a C program written over 20 years: tolerate what Breathe
# cannot cross-reference instead of failing the build.
nitpicky = False
# Cell-ID names a structure `complex` (struct complex), which Sphinx treats as a
# C keyword by default: drop it from the list so those functions are parsed.
c_extra_keywords = ["alignas", "alignof", "bool", "imaginary", "noreturn",
                    "static_assert", "thread_local"]
suppress_warnings = ["c.duplicate_declaration", "duplicate_declaration.c"]
