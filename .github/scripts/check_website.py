"""Run the example on the homepage the way a reader would.

Creates a new project, runs the `cargo add` command shown on the page, and runs
the example against the crates it downloads from crates.io.
"""

import shlex
import subprocess
import tempfile
from html.parser import HTMLParser
from pathlib import Path

PAGE = Path(__file__).resolve().parents[2] / "website" / "index.html"


class CodeBlocks(HTMLParser):
    """Collects the text of each `<pre>` element by its id."""

    def __init__(self) -> None:
        super().__init__()
        self.blocks: dict[str, str] = {}
        self.current: str | None = None

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag == "pre":
            self.current = dict(attrs)["id"]
            self.blocks[self.current] = ""

    def handle_endtag(self, tag: str) -> None:
        if tag == "pre":
            self.current = None

    def handle_data(self, data: str) -> None:
        if self.current is not None:
            self.blocks[self.current] += data


def main() -> None:
    parser = CodeBlocks()
    parser.feed(PAGE.read_text(encoding="utf-8"))
    install = shlex.split(parser.blocks["install"])
    if install[:2] != ["cargo", "add"]:
        raise SystemExit(f"expected a cargo add command, found {install}")

    with tempfile.TemporaryDirectory() as directory:
        project = Path(directory) / "homepage-example"
        subprocess.run(["cargo", "new", "--quiet", str(project)], check=True)
        subprocess.run(install, cwd=project, check=True)
        (project / "src" / "main.rs").write_text(
            "fn main() -> fhe::Result<()> {\n"
            f"{parser.blocks['example']}\n"
            "Ok(())\n}\n",
            encoding="utf-8",
        )
        subprocess.run(["cargo", "run", "--release"], cwd=project, check=True)
    print("The homepage example ran successfully.")


if __name__ == "__main__":
    main()
