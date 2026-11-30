# Build locally: pip install -r docs/requirements.txt && sphinx-build -b html docs docs/build
project = "EVG"
author = "Zezhen Du"
copyright = "2024, Zezhen Du"
extensions = ["myst_parser"]
myst_heading_anchors = 3  # GitHub-style heading anchors, e.g. usage.md#inputs
html_theme = "sphinx_rtd_theme"
exclude_patterns = ["build"]
