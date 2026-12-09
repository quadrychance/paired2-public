import os
import sys

sys.path.insert(0, os.path.abspath(".."))

project = "paired2"
author = "Quadry Chance"
copyright = "2026, Quadry Chance"
release = "0.1.0"

extensions = ["sphinx.ext.autodoc", "sphinx.ext.napoleon", "sphinx.ext.mathjax", "sphinx.ext.viewcode"]
autodoc_mock_imports = ["polars", "pyarrow", "sklearn", "quantile_forest", "joblib", "torch", "astroquery", "tqdm",
                        "scipy"]
autodoc_member_order = "bysource"
napoleon_numpy_docstring = True
html_theme = "sphinx_rtd_theme"
