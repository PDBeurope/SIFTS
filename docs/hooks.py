"""MkDocs hooks for the documentation site."""

from mkdocs.utils import get_relative_url

_GITHUB = "https://github.com/PDBeurope/SIFTS/blob/master/"


def on_page_content(html, page, files, **kwargs):
    """Point the README's GitHub links to docs pages at the site's pages.

    The README links to the docs pages and the quickstart notebook on GitHub,
    so the links work there. The home page includes the README, so on the
    site these links should go to the site's own pages. This runs on the
    HTML, because the README is only included when the Markdown is converted.
    """
    if page.file.src_uri != "index.md":
        return html

    targets = {
        f"docs/{file.src_uri}": file for file in files.documentation_pages()
    }
    targets["notebooks/quickstart.ipynb"] = files.get_file_from_path(
        "quickstart.ipynb"
    )
    for path, file in targets.items():
        html = html.replace(
            f'href="{_GITHUB}{path}"',
            f'href="{get_relative_url(file.url, page.url)}"',
        )
    return html
