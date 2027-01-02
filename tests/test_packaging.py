"""The version is written in three files, so it drifts.

It has drifted twice: once between `pyproject.toml` and `jerlov/__init__.py`,
and once between the working tree and an installed copy. Both were found by
someone noticing a wrong number in output, which is not a method.

These checks only apply to a source tree. Running the suite against an
installed wheel skips them, because `pyproject.toml` and `CITATION.cff` are
not shipped.
"""

from __future__ import annotations

import pathlib
import re

import pytest

import jerlov

ROOT = pathlib.Path(__file__).resolve().parent.parent
source_tree = pytest.mark.skipif(
    not (ROOT / "pyproject.toml").exists(),
    reason="not running from a source tree",
)


def _declared(path: pathlib.Path, pattern: str) -> str:
    match = re.search(pattern, path.read_text(), re.MULTILINE)
    assert match, f"no version found in {path.name}"
    return match.group(1).strip()


@source_tree
def test_the_three_declared_versions_agree():
    toml = _declared(ROOT / "pyproject.toml", r'^version = "(.+?)"')
    cff = _declared(ROOT / "CITATION.cff", r"^version: (.+)$")
    assert jerlov.__version__ == toml, (
        f"jerlov/__init__.py says {jerlov.__version__}, "
        f"pyproject.toml says {toml}"
    )
    assert jerlov.__version__ == cff, (
        f"jerlov/__init__.py says {jerlov.__version__}, "
        f"CITATION.cff says {cff}"
    )


@source_tree
def test_the_version_looks_like_a_release():
    assert re.fullmatch(r"\d+\.\d+\.\d+", jerlov.__version__), (
        f"{jerlov.__version__!r} is not a plain release version"
    )


@source_tree
def test_the_package_under_test_is_the_one_in_this_tree():
    """Guards the sys.path trap that made the examples load an old install."""
    imported = pathlib.Path(jerlov.__file__).resolve().parent
    assert imported == ROOT / "jerlov", (
        f"tests import jerlov from {imported}, not from {ROOT / 'jerlov'}; "
        "run `pip install -e .` in the repository"
    )


@source_tree
def test_every_shipped_table_is_listed_in_DATA_md():
    """A table nobody documented is a table with no provenance."""
    documented = (ROOT / "DATA.md").read_text()
    for csv in sorted((ROOT / "jerlov" / "data").glob("*.csv")):
        assert csv.name in documented, f"{csv.name} is not mentioned in DATA.md"


@source_tree
def test_DATA_md_lists_every_shipped_table_with_its_rows():
    """gregg1990_table1.csv was shipped in 1.10.0 without a row in the
    table of files: the test above found its name in section 35 and was
    content (DECISIONS.md section 81)."""
    import csv
    documented = dict(re.findall(
        r"^\| `([a-z0-9_]+\.csv)` \|.*\| (\d+) \|$",
        (ROOT / "DATA.md").read_text(), re.MULTILINE))
    shipped = {}
    for path in sorted((ROOT / "jerlov" / "data").glob("*.csv")):
        with path.open(newline="", encoding="utf-8") as handle:
            shipped[path.name] = sum(1 for _ in csv.DictReader(handle))
    assert sorted(documented) == sorted(shipped), (
        "DATA.md's table of files and jerlov/data/ differ: "
        f"{sorted(set(documented) ^ set(shipped))}")
    wrong = {name: (int(documented[name]), rows)
             for name, rows in shipped.items()
             if int(documented[name]) != rows}
    assert not wrong, f"rows as DATA.md says, and as shipped: {wrong}"


@source_tree
def test_DATA_md_explains_every_status_a_shipped_table_uses():
    """Nine were in use and not in the table of statuses, two of them
    nowhere in DATA.md at all."""
    import csv
    text = (ROOT / "DATA.md").read_text()
    section = text[text.index("## The `status` column"):
                   text.index("## Sources")]
    explained = set(re.findall(r"^\| `([a-z_]+)` \|", section, re.MULTILINE))
    used = {}
    for path in sorted((ROOT / "jerlov" / "data").glob("*.csv")):
        with path.open(newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                if "status" in row:
                    used.setdefault(row["status"], path.name)
    missing = {s: f for s, f in used.items() if s not in explained}
    assert not missing, f"statuses DATA.md's table does not explain: {missing}"
    unused = explained - set(used)
    assert not unused, f"statuses the table explains but none uses: {unused}"
    # What a caller's own flags may be is a subset of them.
    from jerlov import _data
    assert _data.STATUSES <= explained


@source_tree
def test_the_README_names_only_what_exists():
    """It does not run the README's code, whose inputs are the reader's;
    it checks that every jerlov.<name> written there is one."""
    # Since 1.22.2 the README is an introduction and the topics are on the
    # site (DECISIONS.md section 106); that every public function is
    # mentioned somewhere is checked on the site's map, in test_docs.py.
    text = (ROOT / "README.md").read_text()
    names = set(re.findall(r"\bjerlov\.([A-Za-z_][A-Za-z0-9_]*)", text))
    names |= set(re.findall(r"`([A-Za-z_][A-Za-z0-9_]*)`", text)) \
        & set(dir(jerlov))
    assert len(names) > 5, "the pattern no longer finds the README's names"
    unknown = sorted(n for n in names if not hasattr(jerlov, n))
    assert not unknown, f"the README names jerlov.{unknown}, which do not exist"
    private = sorted(n for n in names
                     if n not in jerlov.__all__ and n != "__version__")
    assert not private, f"the README names {private}, not in jerlov.__all__"


@source_tree
def test_every_example_has_its_list_of_assumptions():
    """The README says every one ends with the assumptions it made.
    sources_disagree.py had none (DECISIONS.md section 81)."""
    headings = ("Before you use any of this", "What each of these assumed",
                "Before you put these in a model", "What this assumed")
    for script in sorted((ROOT / "examples").glob("*.py")):
        titles = re.findall(r'rule\(f?"([^"]*)"', script.read_text())
        assert any(t in headings for t in titles), (
            f"{script.name} has no section listing what it assumed; its "
            f"sections are {titles}")


@source_tree
def test_every_shipped_table_has_a_build_script_or_is_explained():
    """Each table should be regenerable; tools/README.md says so."""
    scripts = " ".join(p.read_text() for p in (ROOT / "tools").glob("*.py"))
    for csv in sorted((ROOT / "jerlov" / "data").glob("*.csv")):
        assert csv.name in scripts, f"no build script writes {csv.name}"


# -- the documentation counts itself -------------------------------------

_SPELLED = ["zero", "one", "two", "three", "four", "five", "six", "seven",
            "eight", "nine", "ten", "eleven", "twelve", "thirteen", "fourteen",
            "fifteen", "sixteen", "seventeen", "eighteen", "nineteen",
            "twenty", "twenty-one", "twenty-two", "twenty-three",
            "twenty-four", "twenty-five", "twenty-six", "twenty-seven", "twenty-eight",
            "twenty-nine", "thirty",
            "thirty-one", "thirty-two",
            "thirty-three", "thirty-four", "thirty-five", "thirty-six",
            "thirty-seven", "thirty-eight", "thirty-nine", "forty", "forty-one",
            "forty-two", "forty-three",
            "forty-four", "forty-five",
            "forty-six", "forty-seven",
            "forty-eight", "forty-nine", "fifty", "fifty-one",
            "fifty-two", "fifty-three", "fifty-four",
            "fifty-five", "fifty-six", "fifty-seven", "fifty-eight",
            "fifty-nine", "sixty"]
WORDS = {word: value for value, word in enumerate(_SPELLED)}
WORDS.update({word.capitalize(): value
              for value, word in enumerate(_SPELLED)})


def _numbered_sections(text: str) -> int:
    return len(re.findall(r"^## \d+\. ", text, re.MULTILINE))


def _confirmed_sections(text: str) -> int:
    return len(re.findall(r"^## \d+\..*\(confirmed", text, re.MULTILINE))


@source_tree
def test_DATA_md_counts_its_own_sections():
    """The opening summary is written by hand and has drifted three times."""
    text = (ROOT / "DATA.md").read_text()
    match = re.search(r"^([\w-]+) entries are recorded below\. ([\w-]+) are confirmed",
                      text, re.MULTILINE)
    assert match, "DATA.md no longer opens with a countable summary"
    claimed_total, claimed_confirmed = (WORDS[g] for g in match.groups())
    assert claimed_total == _numbered_sections(text)
    assert claimed_confirmed == _confirmed_sections(text)


@source_tree
def test_the_zenodo_record_will_carry_what_it_should():
    """`.zenodo.json` is only read at archive time, so nothing else checks it."""
    import json

    record = json.loads((ROOT / ".zenodo.json").read_text())
    assert record["upload_type"] == "software"
    assert record["license"] == "Apache-2.0"
    assert record["creators"], "a record with no author is not citable"
    for creator in record["creators"]:
        assert creator.get("orcid"), (
            f"{creator['name']} has no ORCID, so the record will not attach "
            "to their publication list"
        )
    # Every source the package ships data from should be reachable from the
    # record, not only from DATA.md.
    derived = [r["identifier"] for r in record["related_identifiers"]
               if r["relation"] == "isDerivedFrom"]
    assert len(derived) >= 8, derived


@source_tree
def test_the_README_agrees_with_DATA_md_on_the_count():
    data = (ROOT / "DATA.md").read_text()
    readme = (ROOT / "README.md").read_text()
    match = re.search(r"([\w-]+) entries are\s+documented there: ([\w-]+) confirmed",
                      readme)
    assert match, "the README no longer states the count"
    assert WORDS[match.group(1)] == _numbered_sections(data)
    assert WORDS[match.group(2)] == _confirmed_sections(data)


@source_tree
def test_the_zenodo_description_agrees_with_DATA_md():
    """It has now gone stale four times, and only an archive run reads it."""
    import json

    record = json.loads((ROOT / ".zenodo.json").read_text())
    data = (ROOT / "DATA.md").read_text()
    description = record["description"]

    match = re.search(r"([\w-]+) entries are documented, ([\w-]+) of them confirmed",
                      description)
    assert match, "the Zenodo description no longer states a countable summary"
    assert WORDS[match.group(1)] == _numbered_sections(data), (
        f".zenodo.json says {match.group(1)}, DATA.md has "
        f"{_numbered_sections(data)} sections"
    )
    assert WORDS[match.group(2)] == _confirmed_sections(data)


@source_tree
def test_the_zenodo_record_names_every_shipped_module():
    """A capability the record does not mention is one nobody will find."""
    record = __import__("json").loads((ROOT / ".zenodo.json").read_text())
    described = record["description"].lower()
    for module, phrase in (
        ("scene.py", "veiling"),
        ("colour.py", "srgb"),
        ("shortwave.py", "shortwave"),
        ("backscattering.py", "backscattering coefficient"),
        ("water.py", "scattering coefficients"),
        ("par.py", "photosynthetically available radiation"),
        ("vision.py", "visual pigment"),
        ("monte_carlo.py", "monte carlo method"),
    ):
        assert (ROOT / "jerlov" / module).exists()
        assert phrase in described, (
            f"{module} ships but the Zenodo description never mentions "
            f"{phrase!r}"
        )


@source_tree
def test_every_module_can_find_the_tables_it_reads():
    """A missing data file should fail here, not thirteen tests later.

    `jerlov/data/boss2001_chi.csv` once failed to reach a working copy, and
    the first sign of it was thirteen unrelated-looking FileNotFoundErrors
    deep inside the backscattering tests.
    """
    shipped = {p.name for p in (ROOT / "jerlov" / "data").glob("*.csv")}
    wanted = set()
    for module in (ROOT / "jerlov").glob("*.py"):
        wanted |= set(re.findall(r'_rows\(\s*"([^"]+\.csv)"', module.read_text()))
    assert wanted, "no module reads a table any more, which cannot be right"
    missing = sorted(wanted - shipped)
    assert not missing, (
        f"these are read by jerlov/*.py but not present in jerlov/data/: "
        f"{missing}. Run the matching script in tools/."
    )


@source_tree
def test_every_build_script_produces_a_shipped_table():
    """The other direction: a script whose output never arrived."""
    shipped = {p.name for p in (ROOT / "jerlov" / "data").glob("*.csv")}
    for script in sorted((ROOT / "tools").glob("build_*.py")):
        written = set(re.findall(r'DATA_DIR / "([^"]+\.csv)"', script.read_text()))
        written |= set(re.findall(r'report\(\s*"([^"]+\.csv)"', script.read_text()))
        assert written, f"{script.name} writes no table"
        missing = sorted(written - shipped)
        assert not missing, (
            f"{script.name} writes {missing}, which is not in jerlov/data/"
        )


@source_tree
def test_nothing_reaches_for_a_numpy_2_only_name():
    """`numpy.trapezoid` arrived in NumPy 2.0 and `numpy.trapz` left in it.

    `jerlov._data.trapezoid` resolves whichever exists. This has now been got
    wrong twice: once in colour.py, shipped in 0.1.1, and once in the
    backscattering tests, caught by CI before release. Both times the local
    NumPy was new enough for it to pass.
    """
    offenders = []
    for path in list(ROOT.glob("jerlov/*.py")) + list(ROOT.glob("tests/*.py")) \
            + list(ROOT.glob("tools/*.py")) + list(ROOT.glob("examples/*.py")):
        text = path.read_text()
        for name in ("np.trapezoid", "np.trapz", "numpy.trapezoid",
                     "numpy.trapz"):
            if name + "(" in text:
                offenders.append(f"{path.relative_to(ROOT)}: {name}")
    assert not offenders, (
        "use jerlov._data.trapezoid instead, which resolves whichever name "
        f"the installed NumPy has: {offenders}"
    )


@source_tree
def test_the_files_a_reviewer_looks_for_are_present():
    """JOSS checks for community guidelines; the rest are cheap to keep."""
    for name in ("README.md", "LICENSE", "NOTICE", "CITATION.cff",
                 "CONTRIBUTING.md", "CODE_OF_CONDUCT.md", "CHANGELOG.md",
                 "DATA.md", "DECISIONS.md", ".zenodo.json"):
        assert (ROOT / name).exists(), f"{name} is missing"


@source_tree
def test_contributing_says_how_to_report_and_how_to_contribute():
    """The three things JOSS asks a contributing guide to cover."""
    text = (ROOT / "CONTRIBUTING.md").read_text().lower()
    assert "issues" in text, "no way to report a problem is given"
    assert "pip install -e" in text, "no way to set the package up is given"
    assert "pull request" in text, "no way to contribute a change is given"


@source_tree
def test_the_changelog_covers_the_current_version():
    """A release whose changes are only in a GitHub Release is invisible to
    anyone who installed from PyPI."""
    changelog = (ROOT / "CHANGELOG.md").read_text()
    assert f"## {jerlov.__version__}" in changelog, (
        f"CHANGELOG.md has no entry for {jerlov.__version__}"
    )


@source_tree
def test_type_hints_reach_the_caller():
    """Annotations are useless to a user without the marker file."""
    assert (ROOT / "jerlov" / "py.typed").exists()
    assert '"jerlov" = ["py.typed"]' in (ROOT / "pyproject.toml").read_text(), (
        "py.typed exists but is not listed as package data, so it will not "
        "be installed"
    )


@source_tree
def test_every_cited_section_exists():
    """A reference that leads nowhere is worse than none.

    Error messages and docstrings pointed readers at "README section 10",
    but the README has no numbered sections; the numbered ones are in
    DATA.md. Every "DATA.md section N" cited in the code must exist there,
    and nothing may cite a numbered README section.
    """
    numbered = {
        int(n) for n in re.findall(r"^## (\d+)\. ",
                                   (ROOT / "DATA.md").read_text(), re.M)
    }
    offenders = []
    for path in sorted(list(ROOT.glob("jerlov/*.py"))
                       + list(ROOT.glob("jerlov/data/*.csv"))
                       + list(ROOT.glob("tests/*.py"))
                       + list(ROOT.glob("examples/*.py"))):
        text = path.read_text()
        where = path.relative_to(ROOT)
        for match in re.finditer(r"README (?:sections? )?\d", text):
            if path.name != "test_packaging.py":
                offenders.append(f"{where}: '{match.group(0)}'")
        for first, last in re.findall(
                r"DATA\.md sections? (\d+)(?:\s*(?:-|and)\s*(\d+))?", text):
            for n in {int(first), int(last or first)}:
                if n not in numbered:
                    offenders.append(f"{where}: DATA.md section {n}")
    assert not offenders, f"references to nothing: {offenders}"


@source_tree
def test_every_shipped_table_is_read_by_the_package():
    """Three checked tables used to ship with no public way to reach them:
    one example read a CSV through the private loader instead. A table worth
    shipping is worth an entry point."""
    code = "".join(p.read_text() for p in ROOT.glob("jerlov/*.py"))
    unread = [p.name for p in sorted(ROOT.glob("jerlov/data/*.csv"))
              if p.name not in code]
    assert not unread, f"shipped but never read by the package: {unread}"


@source_tree
def test_examples_use_only_the_public_api():
    offenders = [p.name for p in ROOT.glob("examples/*.py")
                 if "_data" in p.read_text()]
    assert not offenders, f"examples reaching into jerlov._data: {offenders}"


@source_tree
def test_examples_do_not_silence_every_warning():
    """Up to 0.14.2 four places in two examples ignored every warning, and
    six more ignored ProvenanceWarning where nothing raised one. A warning
    an example expects is caught by its category and said in its text; one
    it does not expect should reach the reader. DECISIONS.md section 37."""
    offenders = []
    for path in sorted(ROOT.glob("examples/*.py")):
        for number, line in enumerate(path.read_text().splitlines(), 1):
            if re.search(r"simplefilter\(\s*[\"']ignore[\"']\s*\)", line):
                offenders.append(f"{path.name}:{number}")
    assert not offenders, f"examples ignoring every warning: {offenders}"


@source_tree
def test_CI_runs_the_examples_with_provenance_warnings_as_errors():
    workflow = (ROOT / ".github" / "workflows" / "test.yml").read_text()
    assert "simplefilter('error', jerlov.ProvenanceWarning)" in workflow


@source_tree
def test_CI_runs_the_examples_with_future_warnings_as_errors():
    """An example shows how to call the package, so it must not show a way
    that 0.24.0 replaced (DECISIONS.md section 61)."""
    workflow = (ROOT / ".github" / "workflows" / "test.yml").read_text()
    assert "simplefilter('error', FutureWarning)" in workflow


@source_tree
def test_CI_runs_the_examples_on_the_versions_it_tests():
    """The examples run in a job of their own beside the tests (DECISIONS.md
    section 49); it must cover the same Python and numpy versions."""
    ci = (ROOT / ".github" / "workflows" / "test.yml").read_text()

    def matrix(job):
        block = ci.split(f"\n  {job}:\n", 1)[1].split("\n  lint:", 1)[0]
        block = block.split("\n    steps:", 1)[0]
        return (re.findall(r"python-version: \[(.+?)\]", block),
                re.findall(r'^ +- python-version: "(.+?)"\n +numpy: "(.+?)"',
                           block, re.M))
    tests, examples = matrix("test"), matrix("examples")
    assert tests == examples and tests[0] and tests[1], (tests, examples)
    assert "python -m pytest" not in ci.split("\n  examples:\n", 1)[1]
    assert "examples/*.py" not in ci.split("\n  examples:\n", 1)[0]


@source_tree
def test_ci_pins_the_numpy_pyproject_declares_as_the_floor():
    """The job for the oldest NumPy must run the floor that is claimed, in
    the tests and in the examples: a floor raised in one place and not the
    other is again a claim nobody tests (DECISIONS.md sections 108 and 110)."""
    toml = (ROOT / "pyproject.toml").read_text()
    floor = re.search(r'"numpy>=([0-9.]+)"', toml).group(1)
    ci = (ROOT / ".github" / "workflows" / "test.yml").read_text()
    pins = re.findall(r'pip install "numpy==([0-9.]+)"', ci)
    assert pins == [floor, floor], (
        f"pyproject.toml declares numpy>={floor}; test.yml pins {pins}"
    )


@source_tree
def test_the_python_classifiers_are_the_versions_CI_runs():
    """PyPI shows these. A version listed but never tested is a claim, as
    section 15 of DECISIONS.md found for numpy; one tested but not listed
    is support nobody can see."""
    toml = (ROOT / "pyproject.toml").read_text()
    listed = set(re.findall(
        r'"Programming Language :: Python :: (3\.\d+)"', toml))
    ci = (ROOT / ".github" / "workflows" / "test.yml").read_text()
    matrix = re.search(r"python-version: \[(.+?)\]", ci).group(1)
    tested = set(re.findall(r'"(3\.\d+)"', matrix))
    assert listed == tested, (
        f"pyproject.toml lists Python {sorted(listed)}, CI tests {sorted(tested)}"
    )
    floor = re.search(r'^requires-python = ">=(3\.\d+)"', toml, re.M).group(1)
    assert floor == min(tested, key=lambda v: int(v.split(".")[1])), (
        f"requires-python says >={floor}, but CI's oldest is {min(tested)}"
    )


#: Import name of each distribution an extra installs.
_IMPORTED_AS = {"pytest": "pytest", "openpyxl": "openpyxl",
                "colour-science": "colour",
                "jerlov-native": "_jerlov_native_v1"}


@source_tree
def test_every_optional_extra_is_used_by_something():
    """The `plot` extra installed matplotlib, which nothing imported."""
    toml = (ROOT / "pyproject.toml").read_text()
    block = re.search(
        r"^\[project\.optional-dependencies\]\n(.*?)(?=^\[)", toml,
        re.M | re.S).group(1)
    code = "\n".join(p.read_text() for d in ("jerlov", "tests", "tools",
                                             "examples")
                     for p in (ROOT / d).rglob("*.py"))
    for extra, spec in re.findall(r"^(\w+) = \[(.*)\]$", block, re.M):
        for dist in re.findall(r'"([A-Za-z0-9_.-]+)', spec):
            assert dist in _IMPORTED_AS, (
                f"extra {extra!r} installs {dist}; add its import name to "
                "_IMPORTED_AS"
            )
            name = _IMPORTED_AS[dist]
            # the extension may be absent, so it is imported by name
            assert re.search(rf"^\s*(import|from) {name}\b"
                             rf"|import_module\(\"{name}\"\)", code,
                             re.M), (
                f"extra {extra!r} installs {dist}, which nothing imports"
            )


WORD_COUNTS = {"Eight": 8, "Nine": 9, "Ten": 10, "Eleven": 11, "Twelve": 12,
               "Thirteen": 13, "Fourteen": 14, "Fifteen": 15, "Sixteen": 16,
               "Seventeen": 17, "Eighteen": 18, "Nineteen": 19, "Twenty": 20,
               "Twenty-one": 21, "Twenty-two": 22, "Twenty-three": 23,
               "Twenty-four": 24, "Twenty-five": 25, "Twenty-six": 26,
               "Twenty-seven": 27, "Twenty-eight": 28, "Twenty-nine": 29,
               "Thirty": 30, "Thirty-one": 31, "Thirty-two": 32,
               "Thirty-three": 33, "Thirty-four": 34, "Thirty-five": 35,
               "Thirty-six": 36, "Thirty-seven": 37,
               "Thirty-eight": 38}


@source_tree
def test_the_READMEs_count_the_examples():
    """Both said "Eight scripts", and a ninth was about to make them wrong."""
    scripts = len(list((ROOT / "examples").glob("*.py")))
    for readme in (ROOT / "README.md", ROOT / "examples" / "README.md"):
        match = re.search(r"\b([\w-]+) scripts[,.]", readme.read_text())
        assert match, f"{readme.name} no longer counts the examples"
        assert WORD_COUNTS.get(match.group(1)) == scripts, (
            f"{readme.relative_to(ROOT)} says {match.group(1)} scripts; "
            f"examples/ has {scripts}"
        )
        for script in (ROOT / "examples").glob("*.py"):
            assert script.name in readme.read_text(), (
                f"{readme.relative_to(ROOT)} never mentions {script.name}")


@source_tree
def test_the_tests_read_the_installed_tables_not_the_source_tree():
    """The suite is also run against the wheel, where there is no
    jerlov/data/ beside the tests. test_petzold.py read it from there, and
    the first run against a wheel failed."""
    offenders = []
    for path in (ROOT / "tests").glob("test_*.py"):
        if path.name == "test_packaging.py":
            continue
        if re.search(r'"jerlov"\s*/\s*"data"', path.read_text()):
            offenders.append(path.name)
    assert not offenders, (
        f"{offenders} read tables from the source tree; use "
        "importlib.resources.files('jerlov.data')"
    )


@source_tree
def test_publishing_checks_the_tag_and_runs_the_suite_on_the_wheel():
    workflow = (ROOT / ".github" / "workflows" / "publish.yml").read_text()
    assert "GITHUB_REF_NAME" in workflow and "pyproject.toml" in workflow, (
        "publish.yml no longer compares the tag with the version")
    assert "pytest wheel-tests" in workflow, (
        "publish.yml no longer runs the tests against the installed wheel")


@source_tree
def test_publishing_checks_the_sdist_against_the_repository():
    """The sdist of 1.10.1 had tests/*.py without tests/data/, and none of
    DATA.md, DECISIONS.md or tools/ (DECISIONS.md section 80)."""
    workflow = (ROOT / ".github" / "workflows" / "publish.yml").read_text()
    assert "git\", \"ls-files" in workflow and "missing from the sdist" \
        in workflow, "publish.yml no longer compares the sdist with git"
    manifest = (ROOT / "MANIFEST.in").read_text()
    for needed in ("graft tests", "graft tools", "graft examples",
                   "graft docs", "graft .github", "*.md", ".zenodo.json"):
        assert needed in manifest, f"MANIFEST.in no longer has {needed!r}"
    # Every directory at the top of the tree is either grafted or known
    # not to belong in the sdist.
    grafted = set(re.findall(r"^graft (\S+)$", manifest, re.MULTILINE))
    apart = {"jerlov", "build", "dist"}
    for path in ROOT.iterdir():
        if (path.is_dir() and not path.name.startswith(".")
                and not path.name.endswith(".egg-info")
                and path.name not in apart):
            assert path.name in grafted, (
                f"{path.name}/ is in the tree but not in MANIFEST.in")


def _release_notes_module():
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "release_notes", ROOT / "tools" / "release_notes.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@source_tree
def test_every_version_in_the_changelog_makes_release_notes():
    """The release workflow takes the Release's text from CHANGELOG.md
    (DECISIONS.md section 51): every section must give some, under a
    heading naming the version, one line per paragraph or list item."""
    notes = _release_notes_module()
    changelog = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    versions = re.findall(r"^## (\d+\.\d+\.\d+) — ", changelog, re.M)
    assert jerlov.__version__ in versions
    for version in versions:
        text = notes.release_notes(version, changelog)
        assert text.startswith(f"## jerlov {version}\n\n"), version
        assert "\n## " not in text[3:], version
        body = text.split("\n\n", 1)[1].strip()
        assert body, version
    wrapped = notes.unwrap("one\ntwo\n\n- a\n  b\n  - c\n    d\n\n**E.** e\nf")
    assert wrapped == "one two\n\n- a b\n  - c d\n\n**E.** e f"


@source_tree
def test_release_notes_refuse_a_version_without_a_section():
    notes = _release_notes_module()
    with pytest.raises(ValueError, match="no section for 9.9.9"):
        notes.release_notes("9.9.9", "## 1.0.0 — 2026-01-01\n\ntext\n")
    with pytest.raises(ValueError, match="empty"):
        notes.release_notes("1.0.0", "## 1.0.0 — 2026-01-01\n\n## 0.9.0 — "
                                     "2025-01-01\n\ntext\n")


@source_tree
def test_the_release_comes_after_pypi_and_its_text_is_not_uploaded():
    """Zenodo archives the GitHub Release, so the workflow makes it only
    once PyPI has the version (0.19.0 reached Zenodo and not PyPI), and the
    notes stay out of dist/, which is what PyPI receives."""
    workflow = (ROOT / ".github" / "workflows" / "publish.yml").read_text()
    release = workflow.split("\n  release:\n", 1)[1]
    assert re.search(r"needs: \[decide, build, publish\]", release)
    assert "gh release create" in release
    assert "gh release create" not in workflow.split("\n  release:\n", 1)[0]
    assert "release-notes.md" not in re.sub(r"notes/release-notes\.md", "",
                                            workflow)
    assert "tools/release_notes.py" in workflow.split("\n  publish:\n")[0]



@source_tree
def test_publishing_follows_a_merge_by_itself():
    """Since 1.35.1 publish.yml runs after the tests pass on main for a
    push, and publishes only a version not yet tagged (DECISIONS.md section
    142). Read as text: PyYAML is not a dependency."""
    root = ROOT / ".github" / "workflows"
    workflow = (root / "publish.yml").read_text()
    name = re.search(r"^name: (\S+)$", (root / "test.yml").read_text(),
                     re.M).group(1)
    on = workflow.split("\non:\n", 1)[1].split("\nconcurrency:", 1)[0]
    assert (f"  workflow_run:\n    workflows: [{name}]\n    types: "
            "[completed]\n    branches: [main]\n") in on
    assert "  push:\n    tags:" in on and "  workflow_dispatch:" in on
    jobs = "\n" + workflow.split("\njobs:\n", 1)[1]
    decide = jobs.split("\n  decide:\n", 1)[1].split("\n  build:\n", 1)[0]
    build = jobs.split("\n  build:\n", 1)[1].split("\n  publish:\n", 1)[0]
    release = jobs.split("\n  release:\n", 1)[1]
    condition = " ".join(decide.split("runs-on:", 1)[0].split())
    assert "github.event.workflow_run.conclusion == 'success'" in condition
    assert "github.event.workflow_run.event == 'push'" in condition
    assert "ref: ${{ github.event.workflow_run.head_sha || github.sha }}" \
        in decide
    merged = decide.split('"$GITHUB_EVENT_NAME" = workflow_run ]', 1)[1] \
        .split("elif", 1)[0]
    assert "already tagged; nothing to publish" in merged
    assert "go=false" in merged and "exit 1" not in merged
    by_hand = decide.split('"$GITHUB_EVENT_NAME" = workflow_dispatch ]', 1)[1] \
        .split("else", 1)[0]
    assert "already tagged; raise the version first" in by_hand
    assert "    needs: decide\n    if: needs.decide.outputs.go == 'true'\n" \
        in build
    assert "ref: ${{ needs.decide.outputs.sha }}" in build
    assert "needs: [decide, build, publish]" in release
    assert "TARGET: ${{ needs.decide.outputs.sha }}" in release
    assert '--target "$TARGET"' in release and "GITHUB_SHA\"" not in release
    assert "concurrency:\n  group: publish\n  cancel-in-progress: false" \
        in workflow
