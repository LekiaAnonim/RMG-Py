"""
The importer's Autoconfirm suggestions page. On ANL-Brown (Nov 2026) a confirmed species stayed
in the list until the main loop processed it, and "Reactions matched" said 150 of 138 = 109% for
C2H3, because a CHEMKIN reaction that matched two RMG reactions was counted twice.
"""
import os
import sys

import pytest

pytest.importorskip('cherrypy')  # importChemkin.py serves its web pages with CherryPy

sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import importChemkin as ic  # noqa: E402

from rmgpy.molecule import Molecule  # noqa: E402
from rmgpy.species import Species  # noqa: E402


def matcher():
    mm = ic.ModelMatcher.__new__(ic.ModelMatcher)
    mm.html_head = lambda: '<html>'
    mm._img = lambda species: str(species)
    vinyl, methyl = (Species(label=s, molecule=[Molecule(smiles=s)]) for s in ('[CH]=C', '[CH3]'))
    # C2H3's first CHEMKIN reaction matches two RMG reactions
    mm.votes = {'C2H3': {vinyl: {('r1', 'rmg1a'), ('r1', 'rmg1b'), ('r2', 'rmg2')}},
                'CH3': {methyl: {('r3', 'rmg3')}}}
    mm.chemkin_reactions_dict = {'C2H3': ['r1', 'r2', 'r4'], 'CH3': ['r3']}
    mm.thermo_matches = {'C2H3': {vinyl: [('lib1', 'C2H3'), ('lib2', 'C2H3')]},
                         'CH3': {methyl: [('lib1', 'CH3'), ('lib2', 'CH3')]}}
    mm.identified_labels = []
    mm.manual_matches_to_process = []
    return mm


def test_each_chemkin_reaction_is_counted_once():
    page = matcher().autoconfirm_html()
    assert '2 of 3 = 67%' in page
    assert '3 of 3' not in page


def test_a_confirmed_species_leaves_the_list():
    mm = matcher()
    mm.manual_matches_to_process = [('CH3', list(mm.votes['CH3'])[0])]
    page = mm.autoconfirm_html()
    assert '<tr><td>CH3</td>' not in page
    assert 'Confirmed, waiting to be processed: CH3.' in page
    assert '<tr><td>C2H3</td>' in page
    mm.manual_matches_to_process, mm.identified_labels = [], ['CH3']
    assert '<tr><td>CH3</td>' not in mm.autoconfirm_html()


def test_the_page_says_what_green_and_red_mean():
    assert 'the same thermo under another name' in matcher().autoconfirm_html()
