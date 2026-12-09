# Makefile for Sphinx documentation
#

# You can set these variables from the command line,
# and also from the environment for the first two.
SPHINXOPTS    = 
SPHINXBUILD   = sphinx-build
SOURCEDIR     = .
BUILDDIR      = _build

# Put it first so that "make" without argument is like "make help".
help:
	@$(SPHINXBUILD) -M help "$(SOURCEDIR)" "$(BUILDDIR)" $(SPHINXOPTS) $(O)

.PHONY: help Makefile

# Catch-all target: route all unknown targets to Sphinx using the new
# "make mode" option.  $(O) is meant as a shortcut for $(SPHINXOPTS).
%: Makefile
	@$(SPHINXBUILD) -M $@ "$(SOURCEDIR)" "$(BUILDDIR)" $(SPHINXOPTS) $(O)

# The Chinese manual (the *_zh.rst pages): built with language=zh_CN, the way
# Read the Docs builds the zh_CN translation of the project.  The output goes
# to _build/zh/<format>, apart from the English one; its entry page is
# _build/zh/html/index.html, built from index_zh.rst.
#   make html-zh
.PHONY: html-zh epub-zh latex-zh
html-zh epub-zh latex-zh:
	@$(SPHINXBUILD) -M $(@:%-zh=%) "$(SOURCEDIR)" "$(BUILDDIR)/zh" $(SPHINXOPTS) -D language=zh_CN $(O)