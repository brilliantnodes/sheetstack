"""The command for a whole scroll. The programs that it runs are played here by a small one that fills their folders."""
import subprocess
import sys

import pytest

from sheetstack import whole
from sheetstack.__main__ import named

FIRST, SECOND = ("z00100_t005", "z00100_t008", "z00700_t005a"), ("z00100_u006", "z00100_u009")


@pytest.fixture
def ran(monkeypatch):
    """The commands that were run, as lists of words. `refused` lists surfaces that get no sheets, `stops` a command that fails."""
    said = []

    def play(words, **_):
        assert words[:3] == [sys.executable, "-u", "-m"]
        command, *rest = words[3:]
        said.append([command, *rest])
        if command == ran.stops:
            return subprocess.CompletedProcess(words, 1, "", "")
        if command == "sheetstack":
            surface, sheets = whole.os.path.basename(rest[0]), rest[1]
            if surface in ran.refused:
                return subprocess.CompletedProcess(words, 1, "", f"{surface}: hardly any papyrus\n")
            whole.os.makedirs(sheets, exist_ok=True)
            open(whole.os.path.join(sheets, f"{surface}.json"), "w").close()
            return subprocess.CompletedProcess(words, 0, f"sheet +1 found\n{surface}: 40 s\n", "")
        out = rest[0] if command == "sheetstack.start" else rest[1]
        for name in (SECOND if "--found" in rest else FIRST) if command == "sheetstack.start" else ("something",):
            whole.os.makedirs(whole.os.path.join(out, name), exist_ok=True)
        return subprocess.CompletedProcess(words, 0)

    ran = type("Ran", (), dict(said=said, refused=(), stops=None))
    monkeypatch.setattr(whole.subprocess, "run", play)
    return ran


def go(monkeypatch, out, *options):
    monkeypatch.setattr(sys, "argv", ["", "PHerc0001", str(out), "--together", "1", *options])
    whole.main()


def test_a_whole_scroll_takes_all_steps_and_goes_on_where_it_was(ran, monkeypatch, tmp_path, capsys):
    out = tmp_path / "scroll"
    ran.stops = "sheetstack.join"
    with pytest.raises(SystemExit, match="goes on from here"):
        go(monkeypatch, out)
    assert [c for c, *_ in ran.said] == ["sheetstack.start", *["sheetstack"] * 3, "sheetstack.start", *["sheetstack"] * 2, "sheetstack.join"]
    assert "--found" not in ran.said[0] and ran.said[4][-2:] == ["--found", str(out / "sheets")]
    assert all(words[-3:] == ["--threads", "1", "--new"] and "PHerc0001" in words for c, *words in ran.said if c == "sheetstack")
    assert not (out / "pages").exists() and "[3/3, 0 min to go] z00700_t005a: 40 s" in capsys.readouterr().out
    ran.stops = None
    ran.said.clear()
    go(monkeypatch, out)
    assert [c for c, *_ in ran.said] == ["sheetstack.join", "sheetstack.spiral"]
    assert sorted(p.name for p in out.iterdir()) == ["pages", "rough", "second", "sheets", "spiral"]
    ran.said.clear()
    go(monkeypatch, out)
    assert not ran.said and "pages is there already" in capsys.readouterr().out


def test_its_options_go_to_the_commands_that_know_them(ran, monkeypatch, tmp_path, capsys):
    ran.refused = FIRST[1:2]
    go(monkeypatch, tmp_path, "--rounds", "1", "--core", "4", "--scan", "7", "--height", "100", "700", "--turn", "5", "8", "--longest", "6", "--outwards", "ACW")
    start, *sheets, join, spiral = ran.said
    assert start[2:] == ["--scroll", "PHerc0001", "--scan", "7", "--height", "100", "700", "--turn", "5", "8", "--longest", "6"]
    assert ["--plus" in words for words in sheets] == [True, False, True] and all(words[3:7] == start[2:6] for words in sheets)
    assert join[-2:] == ["--outwards", "ACW"] and "--outwards" not in start + spiral
    said = capsys.readouterr().out
    assert "z00100_t008: hardly any papyrus" in said and "1 of 3 surfaces have no sheets" in said


def test_as_many_surfaces_at_a_time_as_cores_and_memory_allow(monkeypatch):
    monkeypatch.setattr(whole.os, "cpu_count", lambda: 8)
    for gigabytes, many in ((64, 8), (16, 6), (4, 1), (1, 1)):
        monkeypatch.setattr(whole.os, "sysconf", {"SC_PAGE_SIZE": 4096, "SC_PHYS_PAGES": int(gigabytes * 1e9) // 4096}.get, raising=False)
        assert whole.at_a_time() == many
    monkeypatch.delattr(whole.os, "sysconf")
    assert whole.at_a_time() == 8


def test_a_star_stands_for_all_surfaces(tmp_path):
    for name in FIRST:
        (tmp_path / name).mkdir()
    assert named([str(tmp_path / "*"), "not/there"]) == [*(str(tmp_path / name) for name in FIRST), "not/there"]
