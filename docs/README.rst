Building MOM6 documentation
===========================

The documentation site combines a Flint-generated Fortran API reference with
the user and science guide. Docutils renders reStructuredText, Pybtex formats
citations, MathJax renders equations, and Graphviz draws call diagrams.
MathJax loads from a pinned CDN URL when viewing pages containing equations, so
equation rendering requires internet access.  Doxygen, Sphinx, Pandoc, and TeX
are not build dependencies.


Quick start
-----------

Install Python 3.13 or newer and Graphviz (the ``dot`` executable). From the
repository root::

    python3 -m venv .venv-api
    .venv-api/bin/python -m pip install -r docs/requirements-api.txt
    .venv-api/bin/python -m unittest discover -s docs -p 'test_docs.py'
    .venv-api/bin/python docs/build_docs.py --output docs/_build/flint-api

Open ``docs/_build/flint-api/html/index.html``. The output directory must be
new; choose a different ``--output`` directory for subsequent builds.

For a faster content and link check, add ``--graph-depth 0``. To rerender
existing generated reST after a theme change::

    .venv-api/bin/python docs/render_site.py \
        docs/_build/flint-api/rst docs/_build/flint-api/html

The Makefile provides ``html`` and ``check`` shortcuts. For example::

    make -C docs check PYTHON="$PWD/.venv-api/bin/python"
    make -C docs html PYTHON="$PWD/.venv-api/bin/python" \
        OUTPUT=docs/_build/preview GRAPH_DEPTH=0

``OUTPUT`` is relative to the repository root unless it is absolute.


Authoring
---------

* Keep the existing Doxygen-style Fortran comments. Flint converts supported
  markup directly to reST; the Doxygen program is not involved. Unsupported
  commands fail generation with the owning source file in the error.

* Edit the user-guide chapters in ``docs/*.rst`` and the 44 detailed scientific
  chapters in ``src/**/*.rst``. Images live in ``docs/images``; bibliography
  entries live in ``ocean.bib``, ``references.bib``, and ``zotero.bib``.

* Edit ``api-home.rst`` for the landing page and ``api_theme`` for
  presentation.

* Use explicit targets, ``:ref:``, ``:cite:``, and standard reST mathematics.
  Literal blocks preserve ASCII diagrams and their spacing.

* in guide chapters, qualified fortran names such as ``module::procedure()``
  and ``module::type`` automatically link when the generated api contains a
  unique target. lookup ignores case and trailing ``()``. write the full
  qualified name in both prose and tables: the renderer displays short names in
  prose and fully qualified names in tables, preserving case and ``()``.  the
  full name appears on hover. unknown names remain unchanged.  literals, code,
  mathematics, and existing links are not scanned.

* use ``:api:`recon1d_ppm_h4_2019``` for modules or ``:api:`procedure()``` for
  uniquely named procedures. qualified names and explicit link text
  (``:api:`description <module::procedure()>```) are also supported.  missing
  or ambiguous explicit api references fail the build. bare ``procedure()``
  text is not automatically linked.  prefix a qualified target with ``~``, as
  in ``:api:`~mom_remapping::average_value_ppoly()```, to display only
  ``average_value_ppoly()`` while resolving the full name. shortened links show
  their full target name on hover.  explicit roles retain their requested
  display text regardless of location; ordinary qualified names need no role or
  ``~`` markup.

See ``api-deployment.rst`` for source selection, dependencies, rendering,
validation, and deployment.  ``documentation-checks.rst`` describes the
separate API documentation-presence check run by source verification.

For running MOM6 within CESM, see the `NCAR quick start guide
<https://github.com/ESCOMP/MOM_interface/wiki/Quick-Start>`_.


Hosting and history
-------------------

GitHub Actions builds the site and publishes eligible branches through Pages.
Read the Docs runs the same builder through the custom jobs in
``.readthedocs.yml`` and publishes its HTML. Both hosts use the same pinned
dependencies.

The previous documentation pipeline was developed with contributions from
Angus Gibson, Rob Cermak, and Marshall Ward. Its implementation and build
instructions remain available in Git history.
