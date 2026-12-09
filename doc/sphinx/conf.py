import os, sys
import pydata_sphinx_theme

# -- General configuration ------------------------------------------------

project = "FSML"
author = "Sebastian G. Mutz"
year = '2026'
copyright = '{0}, {1}'.format(year, author)

# sphinx extensions
extensions = [
    "myst_parser",
    "sphinx_fortran_domain",
    "sphinx_design",
    "sphinx.ext.intersphinx",
    "sphinx.ext.mathjax",
    "sphinxcontrib.bibtex",
]

# bibtex settings
bibtex_bibfiles = ["references.bib"]
bibtex_default_style = "unsrt"

myst_update_mathjax = True
myst_enable_extensions = [
    "dollarmath",
]

myst_dmath_allow_labels = True
myst_dmath_double_inline = False

# Markdown support
source_suffix = {
    ".rst": "restructuredtext",
    ".md": "markdown",
}

# Entry point, relative to the Sphinx source directory (doc/)
root_doc = "sphinx/index"

# MyST configuration
myst_enable_extensions = [
    "colon_fence",
    "deflist",
]

# Fortran source discovery
fortran_sources = [
    "../../src",
]

fortran_doc_chars = [">", "!"]

# -- Options for HTML output ----------------------------------------------

html_theme = "pydata_sphinx_theme"
html_logo = "media/logo/FSML_small.png"
html_favicon = "../media/logo/FSML_icon.png"

html_theme_options = {
    "pygments_light_style": "nord",
    "pygments_dark_style": "nord",
    "show_prev_next": False,
    "sidebar_includehidden": True,
    "collapse_navigation": True,
    "show_nav_level": 0,
    "navigation_depth": 3,
    "logo": {
       "image_light": "media/logo/FSML_light.png",
       "image_dark": "media/logo/FSML_dark.png",
    },
    "icon_links": [
        {
            "name": "GitHub",
            "url": "https://github.com/sebastian-mutz/fsml",
            "icon": "fa-brands fa-github",
        },
    ],
}

myst_heading_anchors = 3

# These folders are copied to the documentation's HTML output
html_static_path = ['_static']

# These paths are relative to html_static_path
html_css_files = ['css/style.css']

# Exclude generated files
exclude_patterns = [
    "_build",
    "sphinx/_build",
]

suppress_warnings = [
    "myst.xref_missing",
    "myst.header",
]

# title
html_title = '%s' % (project)
