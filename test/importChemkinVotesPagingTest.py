"""
The importer's votes pages show 20 species at a time. On PCI2013/353-Malewicki (426 species
with votes) the votes table was one 2.5 MB page with 1,596 different species drawings. The browser
asked for all the drawings at once, and nginx passes each request on its own connection. CherryPy
listened with a backlog of 5 connections, so while mm.main() held the GIL the operating system
refused most of the requests (1,442 of 1,596 in a test) and the page did not finish loading.
"""
import os
import re
import sys
from types import SimpleNamespace

import pytest

cherrypy = pytest.importorskip('cherrypy')  # importChemkin.py serves its web pages with CherryPy

sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import importChemkin as ic  # noqa: E402

from rmgpy.molecule import Molecule  # noqa: E402
from rmgpy.rmg.model import Species  # noqa: E402


def label(i):
    return 'S{0:02d}'.format(i)


def matcher(count=45):
    """
    `count` CHEMKIN species with votes. S00 has the most votes, S01 the next most, and so on, so
    page 1 shows S00 to S19. The reaction of each species names the species 30 places after it.
    """
    mm = ic.ModelMatcher.__new__(ic.ModelMatcher)
    mm.html_head = lambda: '<html>'
    mm.votes, mm.chemkin_reactions_dict, mm.thermo_dict = {}, {}, {}
    for i in range(count):
        smiles = 'C' * (i % 5 + 1)
        candidate = Species(label=smiles, index=i + 1, molecule=[Molecule(smiles=smiles)])
        candidate.thermo = SimpleNamespace(comment='')
        reaction = '{0} <=> {1}'.format(label(i), label((i + 30) % count))
        mm.votes[label(i)] = {candidate: [(reaction, SimpleNamespace(family='F'))] * (count - i)}
        mm.chemkin_reactions_dict[label(i)] = [reaction]
        mm.thermo_dict[label(i)] = SimpleNamespace(comment='')
    mm.thermo_matches = {}
    mm.species_dict_rmg = {}
    mm.manual_matches_to_process = []
    mm.tentative_matches = []
    mm.get_enthalpy_discrepancy = lambda chemkin_label, species: 0.0
    return mm


def sections(page):
    return re.findall(r"<hr id='([^']*)' />", page)


def test_a_page_shows_twenty_species():
    page = matcher().votes2_html()
    assert sections(page) == [label(i) for i in range(20)]
    assert 'Page 1 of 3.' in page
    assert 'This page shows species 1 to 20.' in page
    assert "<a href='votes2.html?page=2'>next</a>" in page
    assert "<a href='votes2.html?page=3'>last</a>" in page
    # each candidate drawing on the page belongs to a species on the page
    assert len(re.findall(r"<img src='img/", page)) == 20


def test_page_numbers_are_kept_inside_the_range():
    mm = matcher()
    assert sections(mm.votes2_html(page='3')) == [label(i) for i in range(40, 45)]
    assert 'This page shows species 41 to 45.' in mm.votes2_html(page='3')
    assert sections(mm.votes2_html(page='99')) == [label(i) for i in range(40, 45)]
    assert sections(mm.votes2_html(page='0')) == [label(i) for i in range(20)]
    assert sections(mm.votes2_html(page='two')) == [label(i) for i in range(20)]


def test_one_page_has_no_page_links():
    page = matcher(count=5).votes2_html()
    assert sections(page) == [label(i) for i in range(5)]
    assert 'Page 1 of' not in page


def test_a_species_opens_the_page_that_has_it():
    page = matcher().votes2_html(species='S25')
    assert sections(page) == [label(i) for i in range(20, 40)]
    assert 'Page 2 of 3.' in page
    # the "Go to a species" box sends no fragment, so the page scrolls to the species itself
    assert 'document.getElementById("S25")' in page


def test_a_species_without_votes_says_so():
    page = matcher().votes2_html(species='<b>X</b>')
    assert '&lt;b&gt;X&lt;/b&gt; has no votes now.' in page
    assert sections(page) == [label(i) for i in range(20)]
    assert 'getElementById' not in page


def test_the_box_offers_every_species_with_votes():
    page = matcher().votes2_html()
    assert "action='votes2.html'" in page
    assert len(re.findall(r"<option value='S\d\d'>", page)) == 45


def test_a_species_in_a_reaction_links_to_its_own_page():
    page = matcher().votes2_html()
    # S00 reacts with S30 (page 2); S15 reacts with S00 (page 1)
    assert "<a href='votes2.html?species=S30#S30' class='species'>S30</a>" in page
    assert "<a href='#S00' class='species'>S00</a>" in page


def test_species_with_the_same_votes_keep_their_order():
    mm = matcher(count=25)
    for votes in mm.votes.values():
        for candidate in votes:
            votes[candidate] = votes[candidate][:1]  # every species has one vote
    first = sections(mm.votes2_html())
    mm.votes = dict(reversed(list(mm.votes.items())))
    assert sections(mm.votes2_html()) == first == [label(i) for i in range(20)]


def test_the_list_view_is_paged_too():
    page = matcher().votes_html(page='2')
    assert sections(page) == [label(i) for i in range(20, 40)]
    assert "<a href='votes.html?page=3'>next</a>" in page
    assert "action='votes.html'" in page


def test_other_pages_link_to_the_page_of_a_species():
    assert ic.votes_link('CH2(S)') == 'votes2.html?species=CH2%28S%29#CH2%28S%29'


def test_confirm_and_block_return_to_the_same_page(monkeypatch):
    monkeypatch.setattr(cherrypy.serving.request, 'headers',
                        {'Referer': 'https://pr.omethe.us/importer/8107/votes2.html?page=3'}, raising=False)
    assert ic.get_relative_referer('votes2.html') == 'votes2.html?page=3'


def test_the_server_keeps_a_long_queue_of_connections(monkeypatch, tmp_path):
    settings = {}
    monkeypatch.setattr(cherrypy.config, 'update', settings.update)
    monkeypatch.setattr(cherrypy, 'quickstart', lambda *args, **kwargs: None)
    monkeypatch.setattr(cherrypy.server, 'socket_host', cherrypy.server.socket_host)
    monkeypatch.setattr(cherrypy.server, 'socket_port', cherrypy.server.socket_port)
    monkeypatch.setattr(cherrypy.log.access_log, 'propagate', cherrypy.log.access_log.propagate)
    monkeypatch.setattr(ic, 'mm', None, raising=False)
    ic.run_cherry_py_server(SimpleNamespace(host='127.0.0.1', port=8100, output_directory=str(tmp_path)))
    assert settings['server.socket_queue_size'] >= 128
