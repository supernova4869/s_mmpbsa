# Configuration file for the Sphinx documentation builder.
#
# This file only contains a selection of the most common options. For a full
# list see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Path setup --------------------------------------------------------------

# If extensions (or modules to document with autodoc) are in another directory,
# add these directories to sys.path here. If the directory is relative to the
# documentation root, use os.path.abspath to make it absolute, like shown here.
import os
import re
import sys
import sphinx_rtd_theme

sys.path.insert(0, os.path.abspath('..'))


# -- Project information -----------------------------------------------------

project = "s_mmpbsa"
copyright = "2025, Supernova"
author = "Supernova"

# The full version, including alpha/beta/rc tags.
# Read from Cargo.toml, the single source of truth, so the documented
# version cannot lag behind the program.
_repo_root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
with open(os.path.join(_repo_root, "Cargo.toml"), encoding="utf-8") as _cargo:
    release = re.search(r'^version\s*=\s*"([^"]+)"', _cargo.read(), re.MULTILINE).group(1)
version = release


# -- General configuration ---------------------------------------------------

# If your documentation needs a minimal Sphinx version, state it here.
#needs_sphinx = '3.0'

# Add any Sphinx extension module names here, as strings. They can be
# extensions coming with Sphinx (named 'sphinx.ext.*') or your custom
# ones.
extensions = [
    "sphinx.ext.duration",
    "sphinx.ext.doctest",
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.intersphinx",
    "sphinx.ext.viewcode",
    "sphinx_autodoc_typehints",
    "sphinx_copybutton",
]

# Add any paths that contain templates here, relative to this directory.
templates_path = ["_templates"]

# The language of the manual built when sphinx-build is not told otherwise:
# en_US gives the English manual, zh_CN the Chinese one (see below).
language = "en_US"

# The two languages have their own source files: the English pages are
# `<page>.rst`, the Chinese ones `<page>_zh.rst`.  Each build contains one
# language, chosen by the `language` setting (see `_select_language` below).
# Read the Docs builds the Chinese translation of the project with
# `-D language=zh_CN`; a local build does the same with `make html-zh`.
pages = ["introduction", "installation", "quick_start", "usage", "api", "faq"]


def _is_chinese(config):
    """Tell whether the pages built are the Chinese ones."""
    return config.language.lower().replace("-", "_") == "zh_cn"


def _select_language(app, config):
    """Build the Chinese pages for language=zh_CN, the English ones otherwise."""
    is_zh = _is_chinese(config)
    # Both manuals start at the page called index: Read the Docs serves every
    # version from index.html and fails builds that do not have it.  The
    # Chinese entry page is therefore called index as well; its content is
    # index_zh.rst, put in by _include_chinese_index below.
    config.root_doc = "index"
    # The pages of the other language are left out of the build entirely, so
    # that neither site carries untranslated pages.
    other_pages = pages if is_zh else [f"{page}_zh" for page in pages]
    # index_zh.rst is never a page of its own: the Chinese build reads it as
    # the content of the index page.
    config.exclude_patterns += [f"{page}.rst" for page in [*other_pages, "index_zh"]]
    # Used by _templates/layout.html for the version and language links.
    config.html_context["site_language"] = "zh_CN" if is_zh else "en"


def _include_chinese_index(app, docname, source):
    """Make the index page consist of index_zh.rst in the Chinese build."""
    if docname == "index" and _is_chinese(app.config):
        source[0] = ".. include:: index_zh.rst\n"


def setup(app):
    app.connect("config-inited", _select_language)
    app.connect("source-read", _include_chinese_index)

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
# This pattern also affects html_static_path and html_extra_path.
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]


# -- Options for HTML output -------------------------------------------------

# The theme to use for HTML and HTML Help pages.  See the documentation for
# a list of builtin themes.
#
html_theme = "sphinx_rtd_theme"

# Theme options are theme-specific and customize the look and feel of a theme
# further.  For a list of options available for each theme, see the
# documentation.
#
html_theme_options = {
    'collapse_navigation': False,
    'sticky_navigation': True,
    'navigation_depth': 4,
    'includehidden': True,
    'titles_only': False,
}

# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
html_static_path = ['_static']

# Add any extra paths that contain custom files (such as robots.txt or
# .htaccess) here, relative to this directory. These files are copied
# directly to the root of the documentation.
# html_extra_path = []

# Add any paths that contain templates here, relative to this directory.
templates_path = ['_templates']

# The name of an image file (relative to this directory) to place at the top
# of the sidebar.
# html_logo = None

# The name of an image file (within the static path) to use as favicon of the
# docs.  This file should be a Windows icon file (.ico) being 16x16 or 32x32
# pixels large.
# html_favicon = None

# Add custom CSS
html_css_files = [
    'style.css',
]

# Custom sidebar templates, must be a dictionary that maps document names
# to template names.
#
# The default sidebars (for documents that don't match any pattern) are
# defined by theme itself.  Builtin themes are using these templates by
# default:
# html_sidebars = { '**': [ 'localtoc.html', 'relations.html', 'sourcelink.html',
# 'searchbox.html' ] }

# -- Options for intersphinx extension ---------------------------------------

# Example configuration for intersphinx: refer to the Python standard library.
intersphinx_mapping = {
    "python": ("https://docs.python.org/3/", None),
    "sphinx": ("https://www.sphinx-doc.org/en/master/", None),
}

# -- Options for EPUB output

epub_show_urls = "footnote"

# -- Options for autodoc extension -------------------------------------------

autoclass_content = 'both'
autosummary_generate = True

# -- Options for sphinx-autodoc-typehints -----------------------------------

typehints_defaults = "comma"
typehints_use_rtype = False

# -- Options for sphinx-copybutton -------------------------------------------

copybutton_prompt_text = r">>> |\.\.\. |\$ |# |In \[\d+\]: | {2,5}\.\.\.: | {5,8}: "
copybutton_prompt_is_regexp = True

# -- Custom configs ----------------------------------------------------------

# 全局替换，将Rust代码块正确高亮
rst_prolog = """
.. role:: rust(code)
   :language: rust
   :class: highlight
"""