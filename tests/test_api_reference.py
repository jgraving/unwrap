"""The reference is complete: every public function is documented, its examples
run, and the pages of the website list it."""

import doctest
import importlib
import inspect
import pathlib
import re

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
PAGES = ROOT / "docs" / "reference" / "python"
MODULES = sorted(path.stem for path in PAGES.glob("*.md"))

# Modules without a page: internal ones, and tools of the example notebooks.
NOT_LISTED = {"cells", "colab", "integrals", "pinned"}
# Optional packages that a module cannot be imported or tested without.
NEEDS = {"trajectory": "numba", "targets": "shapely", "hmm": "jax"}
# Other names for a function, and the dictionaries of links that the page describes.
ALIASES = {"link": {"shifted_modulo", "rotated_modulo", "NUMPY_LINKS", "PYMC_LINKS", "BAMBI_LINKS"}}


def public(module_name):
    """The functions and classes in ``__all__`` of a module."""
    module = importlib.import_module(f"unwrap.{module_name}")
    return {name: getattr(module, name) for name in module.__all__
            if callable(getattr(module, name))}


def sections(docstring):
    """``{title: text}`` of a docstring in numpydoc format."""
    parts = re.split(r"^(\w[\w ]*)\n-{3,}$", inspect.cleandoc(docstring or ""), flags=re.M)
    return dict(zip(parts[1::2], parts[2::2], strict=True)) | {"": parts[0]}


def documented(text):
    """The names in a "Parameters" section, as in ``lo, hi : float``."""
    return {name.strip("* ") for line in re.findall(r"^(\S[^:\n]*?)(?: :.*)?$", text, re.M)
            for name in line.split(",")}


def undocumented(function, docstring=None):
    """What the docstring of a function leaves out."""
    found = sections(docstring or function.__doc__)
    missing = [] if found[""].strip() else ["a summary"]
    names = documented(found.get("Parameters", "") + found.get("Other Parameters", ""))
    missing += [f"the parameter {p}" for p in inspect.signature(function).parameters
                if p not in ("self", "cls") and p not in names]
    code = inspect.getsource(function)
    if re.search(r"^\s+(return [^N\n]|yield )", code, re.M) and not {"Returns", "Yields"} & set(found):
        missing.append("the returned value")
    return missing


def test_every_module_has_a_page():
    package = {p.stem if p.is_file() else p.name for p in (ROOT / "unwrap").iterdir()
               if not p.name.startswith("_") and (p.suffix == ".py" or (p / "__init__.py").is_file())}
    assert package - NOT_LISTED == set(MODULES)
    nav = (ROOT / "mkdocs.yml").read_text(encoding="utf-8")
    overview = (ROOT / "docs" / "api.md").read_text(encoding="utf-8")
    listed = " ".join(re.findall(r"<!-- functions: (.*) -->", overview)).split()
    assert sorted(listed) == MODULES
    for name in MODULES:
        assert f"reference/python/{name}.md\n" in nav
        assert f"::: unwrap.{name}\n" in (PAGES / f"{name}.md").read_text(encoding="utf-8")


@pytest.mark.parametrize("name", MODULES)
def test_public_functions_are_documented(name):
    if name in NEEDS:
        pytest.importorskip(NEEDS[name])
    problems = {}
    for label, thing in public(name).items():
        if label in ALIASES.get(name, ()):
            continue
        if not inspect.isclass(thing):
            problems[label] = undocumented(inspect.unwrap(thing))
            if "Examples" not in sections(thing.__doc__) and "Alias" not in (thing.__doc__ or ""):
                problems[label] += ["an example"]
            continue
        problems[label] = [] if thing.__doc__ else ["a docstring"]
        for method, function in vars(thing).items():
            if inspect.isfunction(function) and not method.startswith("_"):
                problems[f"{label}.{method}"] = undocumented(function)
    problems = {label: missing for label, missing in problems.items() if missing}
    assert not problems


class CloseNumbers(doctest.OutputChecker):
    """Compares the numbers in an output to the digits that the example shows,
    because the last ones differ between versions of NumPy and SciPy."""

    number = re.compile(r"(?<![\w.])[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:e[-+]?\d+)?(?![\w.])")

    def check_output(self, want, got, optionflags):
        if super().check_output(want, got, optionflags):
            return True
        a, b = self.number.findall(want), self.number.findall(got)
        rest = [" ".join(self.number.sub("#", text).split()) for text in (want, got)]
        if rest[0] != rest[1] or len(a) != len(b):
            return False
        decimals = [len(n.partition(".")[2].split("e")[0]) for n in a]
        return all(abs(float(x) - float(y)) <= (1.5 * 10.0**-d if d else 0) + 1e-6 * abs(float(x))
                   for x, y, d in zip(a, b, decimals, strict=True))


@pytest.mark.parametrize("name", MODULES)
def test_examples_run(name, monkeypatch, tmp_path):
    if name in NEEDS:
        pytest.importorskip(NEEDS[name])
    import matplotlib
    matplotlib.use("Agg")
    module = importlib.import_module(f"unwrap.{name}")
    monkeypatch.chdir(tmp_path)
    runner = doctest.DocTestRunner(checker=CloseNumbers(), optionflags=doctest.NORMALIZE_WHITESPACE)
    with np.printoptions():
        for test in doctest.DocTestFinder().find(module, f"unwrap.{name}"):
            runner.run(test, clear_globs=False)
    assert runner.failures == 0


# ---------------------------------------------------------------- R


def r_exports():
    return set(re.findall(r"^export\((.+)\)$", (ROOT / "NAMESPACE").read_text(encoding="utf-8"), re.M))


def r_topics():
    """``{file: (exported names, text)}`` of the help files."""
    exported, topics = r_exports(), {}
    for path in (ROOT / "man").glob("*.Rd"):
        text = path.read_text(encoding="utf-8")
        topics[path.name] = (exported & set(re.findall(r"^\\alias\{(.+)\}$", text, re.M)), text)
    return topics


def test_every_r_function_is_documented():
    topics = {file: topic for file, topic in r_topics().items() if topic[0]}
    assert set().union(*(names for names, _ in topics.values())) == r_exports()
    for file, (_, text) in topics.items():
        assert "\\value{" in text or "\\format{" in text, f"{file} does not say what is returned"
        called_by_brms = file.startswith(("log_lik_", "posterior_predict_"))
        assert "\\examples{" in text or called_by_brms, f"{file} has no example"


def test_every_r_file_has_a_page():
    files = {re.search(r"documentation in R/([\w-]+)\.R", text)[1] for names, text in r_topics().values() if names}
    nav = (ROOT / "mkdocs.yml").read_text(encoding="utf-8")
    assert files == set(re.findall(r"reference/r/(\w+)\.md\n", nav))
    overview = (ROOT / "docs" / "api-r.md").read_text(encoding="utf-8")
    assert sorted(files) == sorted(" ".join(re.findall(r"<!-- functions: (.*) -->", overview)).split())
