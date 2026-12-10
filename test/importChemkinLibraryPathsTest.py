"""
Tests for the model name and file paths that importChemkin.py writes into the libraries it
saves (the name and shortDesc of ThermoLibrary.py and reactions.py, and "_imported from ..." at
the end of each thermo entry).

On Prometheus each import runs in a draft, a git worktree of RMG-models at
RMG-models-drafts/<number>-<model>/. The importer used the folder's path after "RMG-models", so
the libraries of CombFlame2025_ThinK_1.0 said "drafts/12-CombFlame2025_ThinK_1.0/..." in draft
12 and "drafts/13-..." in draft 13. Pull request comocheng/RMG-models#273 changed 156 thermo
comments only for that reason, which hid the one species that changed.
"""
import os
import subprocess
import sys

import pytest

pytest.importorskip('cherrypy')  # importChemkin.py serves its web pages with CherryPy

sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import importChemkin as ic  # noqa: E402


def git(*args, cwd):
    subprocess.run(['git', *args], cwd=cwd, check=True, capture_output=True,
                   env={**os.environ, 'GIT_AUTHOR_NAME': 't', 'GIT_AUTHOR_EMAIL': 't@t',
                        'GIT_COMMITTER_NAME': 't', 'GIT_COMMITTER_EMAIL': 't@t'})


@pytest.fixture
def importer_folders(tmp_path):
    """A read copy of RMG-models with two models, and a draft (a git worktree) of it."""
    read_copy = tmp_path / 'Importer' / 'RMG-models'
    for model in ('CombFlame2025_ThinK_1.0', 'PCI2019/555-Sun'):
        (read_copy / model).mkdir(parents=True)
        (read_copy / model / 'therm.txt').write_text('THERMO\nEND\n')
        (read_copy / model / 'mech.txt').write_text('ELEMENTS\nEND\n')
    git('init', '-q', cwd=read_copy)
    git('add', '.', cwd=read_copy)
    git('commit', '-q', '-m', 'models', cwd=read_copy)
    draft = tmp_path / 'Importer' / 'RMG-models-drafts' / '13-CombFlame2025_ThinK_1.0'
    git('worktree', 'add', '-q', '-b', 'importer/ThinK/13', str(draft), cwd=read_copy)
    assert (draft / '.git').is_file()
    return read_copy, draft


def test_a_draft_gives_the_model_name_not_the_draft_folder(importer_folders):
    read_copy, draft = importer_folders
    reactions = draft / 'CombFlame2025_ThinK_1.0' / 'mech.txt'
    assert ic.model_name_from_path(str(reactions)) == 'CombFlame2025_ThinK_1.0'


def test_the_draft_and_the_read_copy_give_the_same_text(importer_folders):
    read_copy, draft = importer_folders
    for model in ('CombFlame2025_ThinK_1.0',):
        in_draft = draft / model / 'therm.txt'
        in_copy = read_copy / model / 'therm.txt'
        assert ic.model_name_from_path(str(in_draft)) == ic.model_name_from_path(str(in_copy))
        assert ic.path_in_repository(str(in_draft)) == 'CombFlame2025_ThinK_1.0/therm.txt'
        assert ic.path_in_repository(str(in_copy)) == 'CombFlame2025_ThinK_1.0/therm.txt'


def test_a_model_in_a_sub_folder_keeps_its_whole_path(importer_folders):
    read_copy, draft = importer_folders
    reactions = read_copy / 'PCI2019' / '555-Sun' / 'mech.txt'
    assert ic.model_name_from_path(str(reactions)) == 'PCI2019/555-Sun'
    assert ic.path_in_repository(str(reactions)) == 'PCI2019/555-Sun/mech.txt'
    assert ic.model_name_from_path(str(draft / 'PCI2019' / '555-Sun' / 'mech.txt')) == 'PCI2019/555-Sun'


def test_a_relative_path_is_read_from_the_current_folder(importer_folders, monkeypatch):
    read_copy, draft = importer_folders
    monkeypatch.chdir(draft / 'CombFlame2025_ThinK_1.0')
    assert ic.path_in_repository('therm.txt') == 'CombFlame2025_ThinK_1.0/therm.txt'
    assert ic.model_name_from_path('mech.txt') == 'CombFlame2025_ThinK_1.0'


def test_outside_a_work_tree_the_old_name_is_kept(tmp_path):
    folder = tmp_path / 'somewhere' / 'RMG-models' / 'PCI2019' / '555-Sun'
    folder.mkdir(parents=True)
    if ic.repository_root(str(folder)) is not None:
        pytest.skip('the temporary folder is inside a git work tree')
    assert ic.path_in_repository(str(folder / 'therm.txt')) is None
    assert ic.model_name_from_path(str(folder / 'mech.txt')) == 'PCI2019/555-Sun'
