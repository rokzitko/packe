import re
import unittest

from packe.reference import PROBLEMS


class GitHubMath(unittest.TestCase):
    def test_catalogue_formulas(self):
        # Match code examples too, so shell variables don't start a formula.
        markup = re.compile(r"```.*?```|`[^`]*`|\$\$.*?\$\$|\$[^$]+\$", re.DOTALL)
        for path in [PROBLEMS.parent / "README.md", *sorted(PROBLEMS.rglob("*.md"))]:
            with self.subTest(path=path):
                for token in markup.findall(path.read_text(encoding="utf-8")):
                    if token.startswith(("$", "```math\n")):
                        # GitHub's browser renderer rejects \operatorname and can
                        # silently discard everything from a literal < as HTML.
                        self.assertNotIn(r"\operatorname", token, r"Use \mathop{\mathrm{...}}")
                        self.assertNotIn("<", token, r"Use \lt")
