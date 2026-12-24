"""Day 14/15: the interface helpers, the password gate and the launcher."""
import os
import subprocess

from primerforge import ui


def test_chips_turn_markdown_bold_into_html_and_escape_the_rest():
    h = ui.chips([("Understood as", "organism **H. pylori**; <b>x</b>")])
    assert "<strong>H. pylori</strong>" in h and "&lt;b&gt;" in h


def test_stats_and_tone():
    assert ui.tone(98, 95, 80) == "good"
    assert ui.tone(85, 95, 80) == "warn"
    assert ui.tone(10, 95, 80) == "bad"
    assert ui.tone(None, 95, 80) == ""
    assert "pf-stat good" in ui.stats([("98%", "detected", "good")])


def test_every_tile_prompt_is_understood():
    from primerforge.prompt import parse
    for _ico, title, _d, ex in ui.TILES:
        assert parse(ex).summary(), title


def test_figure_variables_are_defined_for_the_dark_theme():
    for var in ("--ink", "--mut", "--line", "--s1", "--s2", "--s3"):
        assert var in ui.CSS


def test_launcher_is_valid_shell():
    root = os.path.dirname(os.path.dirname(__file__))
    assert subprocess.run(["bash", "-n", os.path.join(root, "start.command")]
                          ).returncode == 0


def test_password_gate_locks_then_opens(monkeypatch):
    from streamlit.testing.v1 import AppTest
    monkeypatch.setenv("PRIMERFORGE_PASSWORD", "pw")
    root = os.path.dirname(os.path.dirname(__file__))
    at = AppTest.from_file(os.path.join(root, "app.py"), default_timeout=60)
    at.run()
    assert len(at.text_input) == 1 and not at.exception
    at.text_input[0].set_value("wrong").run()
    assert at.error
    at.text_input[0].set_value("pw").run()
    assert not at.exception and len(at.button) > 10
