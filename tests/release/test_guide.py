# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0

"""Guide coverage, dependency isolation, menu navigation and notebook controls."""
import ast
import inspect
from pathlib import Path
import subprocess
import sys
from unittest.mock import patch
from urllib.parse import urlparse

import pytest

from WaLSAlib import guide
from WaLSAlib._guide import describe, ENTRIES, MODULES, _notebook, render_html, render_text
from WaLSAlib._guide_source import source_tree


def test_catalogue_covers_public_scientific_exports():
    for module, source in [('ConvexHull', 'WaLSA_ConvexHull.py'),
                           ('ConvexHull', 'WaLSA_Eigenfunctions.py'),
                           ('PoreBoundary', 'WaLSA_PoreBoundary.py')]:
        exported = next(ast.literal_eval(n.value) for n in source_tree(source).body
                        if isinstance(n, ast.Assign)
                        and any(isinstance(t, ast.Name) and t.id == '__all__' for t in n.targets))
        sources = {source, 'WaLSA_ConvexHull.py'} if module == 'PoreBoundary' else {source}
        actual = {e['symbol'] for e in ENTRIES if e['module'] == module and e['source'] in sources}
        assert set(exported) - {n for n in exported if n.endswith('Error')} <= actual
    from WaLSAlib import BrightPoints, SoFT, PoreBoundary
    assert set(PoreBoundary.__all__) <= {e['key'] for e in ENTRIES if e['module'] == 'PoreBoundary'}
    assert set(BrightPoints.__all__) <= {e['key'] for e in ENTRIES if e['module'] == 'BrightPoints'}
    assert set(SoFT.__all__) - {'core', 'extras'} <= {e['key'] for e in ENTRIES if e['module'] == 'SoFT'}
    assert {e['module'] for e in ENTRIES} == set(MODULES)
    assert len({(e['module'], e['key']) for e in ENTRIES}) == len(ENTRIES)


@pytest.mark.parametrize('entry', ENTRIES, ids=lambda e: e['module']+'.'+e['key'])
def test_each_routine_has_complete_guidance_and_local_documentation(entry):
    content = describe(entry['module'], entry['key'])
    rendered = render_text(content, all_parameters=True)
    assert content['outputs'] and content['call'] and content['signature']
    for row in content['parameters'] + content['forwarded']:
        assert row['name'] in rendered and row['default'] in rendered
        assert row['description'] and not row['description'].startswith('See the linked')
    for config in content['configs']:
        for row in config['parameters']:
            assert row['description'] and not row['description'].startswith('See the linked')
            assert row['name'] in rendered and row['default'] in rendered
    root = Path(__file__).resolve().parents[2]
    for key in ('docs', 'module_docs', 'note_docs'):
        url = urlparse(content[key])
        assert url.netloc == 'lib.WaLSA.tools'
        # The source distribution contains release guides, rather than the complete website.
        if (root / 'mkdocs.yml').is_file():
            relative = url.path.strip('/')
            assert (root / 'docs' / (relative+'.md')).is_file() or (root / 'docs' / relative / 'index.md').is_file()
    assert content['docs'] in render_html(content, all_parameters=True)


def test_real_defaults_and_config_fields_agree_with_the_guide():
    from WaLSAlib import BrightPoints, PoreBoundary, ConvexHull, LineFit
    for module, name, obj in [('LineFit', 'LineFit', LineFit),
                              ('BrightPoints', 'analyse', BrightPoints.analyse),
                              ('BrightPoints', 'DetectionConfig', BrightPoints.DetectionConfig),
                              ('BrightPoints', 'LinkConfig', BrightPoints.LinkConfig),
                              ('BrightPoints', 'AssociationConfig', BrightPoints.AssociationConfig),
                              ('PoreBoundary', 'BoundaryConfig', PoreBoundary.BoundaryConfig),
                              ('PoreBoundary', 'segment_sequence', PoreBoundary.segment_sequence),
                              ('ConvexHull', 'analyse_image', ConvexHull.analyse_image),
                              ('ConvexHull', 'solve_eigenfunctions', ConvexHull.solve_eigenfunctions)]:
        expected = inspect.signature(obj).parameters
        rows = describe(module, name)['parameters']
        assert [p['name'].lstrip('*') for p in rows] == list(expected)
        for row in rows:
            parameter = expected[row['name'].lstrip('*')]
            if parameter.default is inspect.Parameter.empty:
                assert row['default'] == 'Required'
            elif not row['default'].endswith('()'):
                assert ast.literal_eval(row['default']) == parameter.default


def test_forwarded_keywords_and_configuration_defaults_are_expanded():
    solver = describe('ConvexHull', 'compare_eigenfunctions')
    assert {p['name'] for p in solver['forwarded']} == {
        'tolerance', 'residual_tolerance', 'max_iterations', 'max_interior_points'}
    for task in ('minimum_error_threshold', 'otsu_threshold'):
        names = {p['name'] for p in describe('ConvexHull', task)['forwarded']}
        assert {'bins', 'bin_width', 'histogram', 'location', 'mask', 'min_class_probability'} == names
    bp = describe('brightpoints', 'analyse')
    assert {c['name'] for c in bp['configs']} == {'DetectionConfig', 'LinkConfig'}
    assert {p['name']: p['default'] for p in bp['parameters'][-4:]} == {
        'temporal_refinement': 'True', 'area_ratio': '1.5',
        'position_radii': '1.0', 'min_dip': '0.1',
    }
    assert len(bp['configs'][0]['parameters']) == 13
    assert len(describe('LineFit', 'LineFit')['parameters']) == 55


def test_guide_import_and_browsing_do_not_load_science_or_notebook_packages():
    script = '''
import sys, importlib.abc
class Block(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname.split('.')[0] in {'numpy', 'scipy', 'skimage', 'pandas', 'astropy',
                                     'matplotlib', 'torch', 'lightning', 'PyQt5', 'ipywidgets', 'IPython'}:
            raise AssertionError('Unexpected import: ' + fullname)
sys.meta_path.insert(0, Block())
from WaLSAlib import guide
from WaLSAlib._guide import ENTRIES
for entry in ENTRIES:
    guide(entry['module'], entry['key'], interface='terminal')
'''
    result = subprocess.run([sys.executable, '-c', script], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert 'softg' in result.stdout and 'https://lib.WaLSA.tools/' in result.stdout


def test_terminal_menus_all_parameters_back_invalid_and_quit(capsys):
    answers = ['invalid', '1', '1', '1', 'a', 'b', 'b', 'b', 'q']
    with patch('builtins.input', side_effect=answers):
        guide(interface='terminal')
    output = capsys.readouterr().out
    assert 'Enter a listed number' in output
    assert 'LineFit(' in output and 'reversal_weak_peak_min_rel' in output
    assert 'All inputs and keywords:' in output
    assert 'Module' in output and 'Guide closed.' in output
    with patch('builtins.input', side_effect=EOFError):
        guide(interface='terminal')
    assert 'Guide closed.' in capsys.readouterr().out


def test_direct_guidance_is_noninteractive_and_errors_are_clear(capsys):
    with patch('builtins.input', side_effect=AssertionError('Unexpected prompt')):
        assert guide('brightpoints', 'analyse', interface='terminal') is None
    assert 'All inputs and keywords:' in capsys.readouterr().out
    with pytest.raises(ValueError, match='Specify module'):
        guide(task='analyse')
    with pytest.raises(ValueError, match='Unknown module'):
        guide('missing')
    with pytest.raises(ValueError, match='Unknown task'):
        guide('BrightPoints', 'missing')
    with pytest.raises(ValueError, match='interface must'):
        guide(interface='missing')


def test_missing_notebook_dependency_has_installation_and_docs_guidance():
    original = __import__
    def importing(name, *args, **kwargs):
        if name == 'ipywidgets':
            raise ModuleNotFoundError('ipywidgets')
        return original(name, *args, **kwargs)
    with patch('builtins.__import__', side_effect=importing), pytest.raises(ModuleNotFoundError) as caught:
        guide(interface='notebook')
    assert 'WaLSAlib[guide]' in str(caught.value)
    assert 'https://lib.WaLSA.tools/getting-started/interactive-guide/' in str(caught.value)


def test_notebook_dropdowns_cover_every_task_without_stale_content():
    pytest.importorskip('ipywidgets')
    with patch('IPython.display.display') as display:
        controls = _notebook('BrightPoints', 'analyse')
        display.assert_called_once_with(controls)
    _, modules, groups, routines, all_parameters, output = controls.children
    assert modules.value == 'BrightPoints' and routines.value == 'analyse'
    for module in MODULES:
        modules.value = module
        available_groups = list(groups.options)
        for group in available_groups:
            groups.value = group
            for routine in list(routines.options):
                routines.value = routine
                assert routine in output.value
                assert describe(module, routine)['docs'] in output.value
                all_parameters.value = True
                for row in describe(module, routine)['parameters']:
                    assert row['name'] in output.value
                all_parameters.value = False
    controls.close()


def test_auto_selects_the_notebook_frontend_for_jupyter_kernels():
    pytest.importorskip('IPython')
    shell = type('ZMQInteractiveShell', (), {})()
    with patch('IPython.get_ipython', return_value=shell), patch('WaLSAlib._guide._notebook') as notebook:
        guide('SoFTg')
        notebook.assert_called_once_with('SoFTg', None)


def test_html_escapes_descriptions_and_examples():
    content = describe('BrightPoints', 'analyse')
    content['call'] = '<script>alert("test")</script>'
    content['outputs'] = 'x < y & y > z'
    rendered = render_html(content, all_parameters=True)
    assert '<script>' not in rendered
    assert '&lt;script&gt;' in rendered
    assert 'x &lt; y &amp; y &gt; z' in rendered


def test_pore_guide_demonstrates_boundary_outputs_before_advanced_settings():
    for routine in ('segment', 'segment_sequence', 'extract_boundary'):
        content = describe('PoreBoundary', routine)
        rendered = render_html(content)
        assert rendered.index('What you get') < rendered.index('Required inputs and common options')
        assert 'boundary' in content['use']
        ast.parse(content['call'])
        ast.parse(content['use'])
    assert 'convexified' not in describe('PoreBoundary', 'segment')['summary'].lower()
    from WaLSAlib import PoreBoundary, ConvexHull
    assert PoreBoundary.extract_boundary is ConvexHull.extract_boundary
    assert PoreBoundary.BoundaryResult is ConvexHull.BoundaryResult


def test_radial_signal_guide_explains_the_returned_time_angle_grid():
    content = describe('PoreBoundary', 'radial_signal')
    assert 'number of frames, number of angles' in content['outputs']
    assert 'radial.radii' in content['use']
    assert 'mean_centroid' in content['call']
    assert 'intersection_counts' in render_text(content, all_parameters=True)
    ast.parse(content['call'])
    ast.parse(content['use'])
