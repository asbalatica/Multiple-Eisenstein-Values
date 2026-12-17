"""Render each short example in a fresh Sage session and in Sage's Python."""
from contextlib import redirect_stdout
from io import StringIO
from textwrap import indent

from docutils import nodes
from docutils.statemachine import StringList
from pygments.lexer import Lexer
from pygments.lexers.python import PythonLexer
from pygments.token import Generic
from sage.repl.preparse import preparse
from sphinx import addnodes
from sphinx.util.docutils import SphinxDirective


class SageConsole(Lexer):
    name = "Sage console"

    def get_tokens_unprocessed(self, text):
        lexer = PythonLexer()
        offset = 0
        for line in text.splitlines(keepends=True):
            if line.startswith("sage: "):
                yield offset, Generic.Prompt, "sage: "
                for pos, token, value in lexer.get_tokens_unprocessed(line[6:]):
                    yield offset + 6 + pos, token, value
            else:
                yield offset, Generic.Output, line
            offset += len(line)


def session(lines, sage):
    ns = {}
    prompt = "sage: " if sage else ">>> "
    code = "from sage.all import *"
    exec(code, ns)
    transcript = [] if sage else [prompt + code]
    results = []
    for line in lines:
        if not line.strip():
            continue
        with redirect_stdout(StringIO()) as out:
            exec(compile(preparse(line) if sage else line, "<example>", "single"), ns)
        result = out.getvalue().rstrip()
        results.append(result)
        transcript.append(prompt + line)
        if result:
            transcript.append(result)
    return "\n".join(transcript), results


class SageExample(SphinxDirective):
    """One complete statement per line. Both displayed versions must agree."""
    has_content = True

    def run(self):
        self.assert_has_content()
        try:
            sage, a = session(self.content, True)
            python, b = session(self.content, False)
            if a != b:
                raise ValueError(f"Outputs differ between Sage and Python\n{sage}\n{python}")
        except Exception as exc:
            raise self.error(f"{exc!r}\n" + "\n".join(self.content)) from exc
        lines = []
        for name, lexer, text in [("Sage", "sagecon", sage), ("Python", "pycon", python)]:
            lines.extend([f".. tab:: {name}", "", f"   .. code-block:: {lexer}", ""])
            lines.extend(indent(text, "      ").splitlines())
            lines.append("")
        container = nodes.container()
        self.state.nested_parse(StringList(lines, source=self.env.docname),
                                self.content_offset, container)
        # Both prompts execute the same commands and give the same output.
        transcript = nodes.literal_block(sage, sage, language="sagecon")
        return [addnodes.only("", transcript, expr="latex"),
                addnodes.only("", *container.children, expr="not latex")]


def setup(app):
    app.add_lexer("sagecon", SageConsole)
    app.add_directive("sage", SageExample)
