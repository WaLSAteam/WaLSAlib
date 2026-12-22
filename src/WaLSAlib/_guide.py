# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0

"""Interactive calling guide for terminal sessions and Python notebooks."""
from __future__ import annotations

import argparse
import html
import sys
import textwrap

from ._guide_catalogue import COMMON_NOTES, DOCS, ENTRIES, FIELD_NOTES, MODULES, PARAMETER_NOTES
from ._guide_source import parameters, result_members, signature, summary


def _module(name):
    for key in MODULES:
        if key.casefold() == name.casefold():
            return key
    raise ValueError(f"Unknown module {name!r}. Choose from: {', '.join(MODULES)}")


def _entry(module, task):
    for item in ENTRIES:
        if item['module'] == module and task.casefold() in {
            item['key'].casefold(), item['public'].casefold(), item['symbol'].casefold()}:
            return item
    raise ValueError(f"Unknown task {task!r} for {module}. Open guide({module!r}) to browse its tasks.")


def _description(item, parameter, symbol):
    name = parameter.name.lstrip('*')
    if name in FIELD_NOTES.get(symbol, {}):
        return FIELD_NOTES[symbol][name]
    if item['module'] == 'ConvexHull' and item['key'] == 'analyse_image':
        if name == 'selection':
            return "Initial choice: 'largest' area or 'longest' contour; track controls overlap in later frames."
        if name == 'seed':
            return 'Target (x, y), or one pair per frame; a fixed seed initialises overlap tracking.'
    if item['module'] == 'ConvexHull' and item['key'] == 'boundaries_from_idl' and name == 'boundary':
        return 'NaN-padded coordinate cube of shape (2, number of frames, maximum vertices).'
    if parameter.name.startswith('**'):
        return 'Expanded keyword options are listed below.'
    if name == 'boundaries':
        return 'Ordered (x, y) polygon arrays; supply one or more positional polygons to make_eigenfunction_grid.'
    if symbol == 'extract_boundary' and name == 'threshold':
        return 'Intensity level in the same units as the image; None estimates the level from its histogram.'
    if symbol == 'extract_boundary' and name == 'method':
        return "Choose 'otsu' or 'met' for automatic threshold estimation."
    module = item.get('parameter_module', item['module'])
    return PARAMETER_NOTES[module].get(name, COMMON_NOTES.get(name, 'See the linked reference for this field.'))


def _rows(item, relative=None, symbol=None):
    return tuple(dict(name=p.name, default=p.default, annotation=p.annotation,
                      kind=p.kind, description=_description(item, p, symbol or item['symbol']))
                 for p in parameters(relative or item['source'], symbol or item['symbol']))


def describe(module, task):
    """Return guide content without importing or executing an analysis."""
    module = _module(module)
    item = _entry(module, task)
    rows = _rows(item)
    required = {p['name'] for p in rows if p['default'] == 'Required'}
    common = required | set(item['common'])
    if not item['common']:
        common.update(p['name'] for p in rows[:8])
    configs = tuple(dict(name=symbol, summary=summary(relative, symbol),
                         parameters=_rows(item, relative, symbol))
                    for relative, symbol in item['configs'])
    result_fields = tuple(dict(name=symbol, summary=summary(relative, symbol),
                               fields=tuple((name, FIELD_NOTES.get(symbol, {}).get(name, meaning))
                                            for name, meaning in result_members(relative, symbol)))
                          for relative, symbol in item['results'])
    forwarded = ()
    if item['forward']:
        relative, symbol, excluded = item['forward']
        forwarded = tuple(row for row in _rows(item, relative, symbol)
                          if row['name'] not in excluded)
    call = item['call']
    if call is None:
        arguments = [p['name'] for p in rows if p['default'] == 'Required']
        if any(p['name'].startswith('*') and not p['name'].startswith('**') for p in rows):
            arguments.insert(0, 'boundary')
        call = 'result = ' + item['public'] + '(' + ', '.join(arguments) + ')'
    return dict(module=module, task=item['key'], group=item['group'],
                signature=signature(item['source'], item['symbol'], item['public']),
                summary=summary(item['source'], item['symbol']),
                call=MODULES[module]['import_line'] + '\n' + call,
                parameters=rows, common=common, configs=configs, outputs=item['output'],
                results=result_fields, forwarded=forwarded, notes=item['notes'],
                use=item.get('use', ''),
                docs=DOCS+item['docs'], module_docs=DOCS+MODULES[module]['docs'],
                module_note=MODULES[module]['note'], note_docs=DOCS+MODULES[module]['note_docs'])


def _text_table(rows):
    lines = []
    for p in rows:
        annotation = ': ' + p['annotation'] if p['annotation'] else ''
        lines.append(f"  {p['name']}{annotation} — {p['default']} [{p['kind']}]")
        lines.extend(textwrap.wrap(p['description'], width=92, initial_indent='    ', subsequent_indent='    '))
    return '\n'.join(lines)


def render_text(content, *, all_parameters=False):
    """Format terminal guidance, including documentation addresses."""
    rows = content['parameters']
    visible = rows if all_parameters else tuple(p for p in rows if p['name'] in content['common'])
    lines = [f"WaLSAlib · {content['module']} · {content['task']}", content['summary'], '',
             'What you get:', textwrap.fill(content['outputs'], width=92), '']
    if content['notes']:
        lines += [textwrap.fill(content['notes'], width=92), '']
    lines += ['Calling example (use your own input data):', content['call'], '']
    if content['use']:
        lines += ['Use the result:', content['use'], '']
    lines += ['All inputs and keywords:' if all_parameters else 'Required inputs and common options:', _text_table(visible)]
    if len(visible) < len(rows):
        lines.append(f"  {len(rows)-len(visible)} additional parameters: select All parameters to show their descriptions.")
    if content['forwarded']:
        lines += ['', 'Additional forwarded keyword options:', _text_table(content['forwarded'])]
    for config in content['configs']:
        lines += ['', config['name'] + ' — complete configuration defaults:',
                  config['summary'], _text_table(config['parameters'])]
    for result in content['results']:
        lines += ['', result['name'] + ' fields and properties:', result['summary']]
        lines += ['  ' + name + (': ' + meaning if meaning else '') for name, meaning in result['fields']]
    lines += ['', 'Complete signature:', content['signature'], '', content['module_note'], 'Additional guidance: ' + content['note_docs'],
              'Docs: ' + content['docs'], 'Module guide: ' + content['module_docs']]
    return '\n'.join(lines)


def _html_table(rows):
    esc = html.escape
    style = 'style="text-align:left;vertical-align:top;padding:.45em .6em;"'
    lines = ['<table style="width:100%;text-align:left;"><thead><tr>',
             *[f'<th {style}>{title}</th>' for title in ('Input / keyword', 'Default', 'Meaning')],
             '</tr></thead><tbody>']
    for p in rows:
        annotation = (': ' + p['annotation']) if p['annotation'] else ''
        lines.append(f'<tr><td {style}><code>' + esc(p['name']+annotation) + '</code><br><small>' + esc(p['kind'])
                     + f'</small></td><td {style}><code>' + esc(p['default']) + f'</code></td><td {style}>'
                     + esc(p['description']) + '</td></tr>')
    return ''.join(lines) + '</tbody></table>'


def render_html(content, *, all_parameters=False):
    """Format notebook guidance with escaped text and linked references."""
    esc = html.escape
    rows = content['parameters']
    visible = rows if all_parameters else tuple(p for p in rows if p['name'] in content['common'])
    chunks = [f"<h3>{esc(content['module'])} · {esc(content['task'])}</h3>",
              '<p>'+esc(content['summary'])+'</p>',
              '<h4>What you get</h4><p>'+esc(content['outputs'])+'</p>']
    if content['notes']:
        chunks.append('<p>'+esc(content['notes'])+'</p>')
    chunks += ['<h4>Calling example</h4><p>Use your own input data and adjust the example settings.</p>',
               '<pre style="white-space:pre-wrap;overflow-wrap:anywhere;">'+esc(content['call'])+'</pre>']
    if content['use']:
        chunks += ['<h4>Use the result</h4>',
                   '<pre style="white-space:pre-wrap;overflow-wrap:anywhere;">'+esc(content['use'])+'</pre>']
    chunks += ['<h4>'+('All inputs and keywords' if all_parameters else 'Required inputs and common options')+'</h4>',
               _html_table(visible)]
    if len(visible) < len(rows):
        chunks.append('<p>Select <strong>All parameters</strong> to display every keyword description.</p>')
    if content['forwarded']:
        chunks += ['<h4>Additional forwarded keyword options</h4>', _html_table(content['forwarded'])]
    for config in content['configs']:
        chunks += [('<details open>' if all_parameters else '<details>')+'<summary>'+esc(config['name'])+' — configuration settings</summary><p>'
                   +esc(config['summary'])+'</p>', _html_table(config['parameters']), '</details>']
    for result in content['results']:
        chunks += [('<details open>' if all_parameters else '<details>')+'<summary>'+esc(result['name'])+' — all returned fields</summary><p>'
                   +esc(result['summary'])+'</p><ul>']
        chunks += ['<li><code>'+esc(name)+'</code>: '+esc(meaning)+'</li>' for name, meaning in result['fields']]
        chunks += ['</ul></details>']
    chunks += ['<details><summary>Complete signature</summary><pre style="white-space:pre-wrap;overflow-wrap:anywhere;">'+esc(content['signature'])+'</pre></details>',
               '<p>'+esc(content['module_note'])+' <a href="'+esc(content['note_docs'], quote=True)+'">Additional guidance</a>.</p>',
               '<p><a href="'+esc(content['docs'], quote=True)+'">API documentation</a> · '
               '<a href="'+esc(content['module_docs'], quote=True)+'">Module guide</a></p>']
    return '<div style="max-width:100%;overflow-x:auto;">'+''.join(chunks)+'</div>'


def _choose(title, options):
    print('\n' + title)
    for number, (label, _) in enumerate(options, 1):
        print(f"  {number}. {label}")
    print('  b. Back    q. Quit')
    while True:
        answer = input('Choose: ').strip().casefold()
        if answer in {'q', 'quit'}:
            raise _QuitGuide
        if answer in {'b', 'back'}:
            return None
        if answer.isdigit() and 1 <= int(answer) <= len(options):
            return options[int(answer)-1][1]
        print('Enter a listed number, b or q.')


class _QuitGuide(Exception):
    pass


def _terminal(module=None, task=None):
    try:
        if module and task:
            print(render_text(describe(module, task), all_parameters=True))
            return
        print('WaLSAlib calling guide — choose a module, task and routine.')
        print('Docs: ' + DOCS)
        fixed_module = module
        while True:
            selected = fixed_module or _choose('Module', [(m, m) for m in MODULES])
            if selected is None:
                return
            print(MODULES[selected]['note'])
            print('Docs: '+DOCS+MODULES[selected]['note_docs'])
            while True:
                items = [e for e in ENTRIES if e['module'] == selected]
                groups = list(dict.fromkeys(e['group'] for e in items))
                group = _choose('Task', [(g, g) for g in groups])
                if group is None:
                    break
                while True:
                    routines = [e for e in items if e['group'] == group]
                    key = _choose('Routine', [(e['key'], e['key']) for e in routines])
                    if key is None:
                        break
                    content = describe(selected, key)
                    print('\n' + render_text(content))
                    while True:
                        answer = input('\n[a] All parameters  [b] Routines  [q] Quit: ').strip().casefold()
                        if answer in {'q', 'quit'}:
                            return
                        if answer in {'b', 'back'}:
                            break
                        if answer in {'a', 'all'}:
                            print('\n' + render_text(content, all_parameters=True))
                        else:
                            print('Enter a, b or q.')
            if fixed_module:
                return
    except (_QuitGuide, EOFError, KeyboardInterrupt):
        print('\nGuide closed.')


def _notebook(module=None, task=None):
    try:
        import ipywidgets as widgets
        from IPython.display import display
    except ImportError as exc:
        raise ModuleNotFoundError(
            "Notebook dropdowns require: pip install 'WaLSAlib[guide]'. "
            "Restart the kernel, or use guide(module, task, interface='terminal') for text. "
            "Docs: " + DOCS + 'getting-started/interactive-guide/'
        ) from exc
    module_menu = widgets.Dropdown(options=list(MODULES), value=module or next(iter(MODULES)), description='Module:', layout=widgets.Layout(width='100%', max_width='640px'))
    group_menu = widgets.Dropdown(description='Task:', layout=widgets.Layout(width='100%', max_width='640px'))
    routine_menu = widgets.Dropdown(description='Routine:', layout=widgets.Layout(width='100%', max_width='640px'))
    show_all = widgets.Checkbox(value=False, description='All parameters')
    output = widgets.HTML()
    busy = False

    def refresh_content(change=None):
        if not busy and routine_menu.value:
            output.value = render_html(describe(module_menu.value, routine_menu.value), all_parameters=show_all.value)

    def refresh_routines(change=None):
        nonlocal busy
        if busy:
            return
        busy = True
        try:
            routine_menu.options = [e['key'] for e in ENTRIES if e['module'] == module_menu.value and e['group'] == group_menu.value]
        finally:
            busy = False
        refresh_content()

    def refresh_groups(change=None):
        nonlocal busy
        busy = True
        try:
            group_menu.options = list(dict.fromkeys(e['group'] for e in ENTRIES if e['module'] == module_menu.value))
        finally:
            busy = False
        refresh_routines()

    module_menu.observe(refresh_groups, names='value')
    group_menu.observe(refresh_routines, names='value')
    routine_menu.observe(refresh_content, names='value')
    show_all.observe(refresh_content, names='value')
    refresh_groups()
    if task:
        item = _entry(module_menu.value, task)
        group_menu.value = item['group']
        routine_menu.value = item['key']
    controls = widgets.VBox([widgets.HTML('<p>Choose a module, task and routine to see the inputs, outputs and example code. '
                                         '<a href="'+DOCS+'getting-started/interactive-guide/">Guide documentation</a>.</p>'),
                             module_menu, group_menu, routine_menu, show_all, output])
    display(controls)
    return controls


def guide(module=None, task=None, *, interface='auto'):
    """Browse calling sequences, inputs, defaults and outputs for WaLSAlib.

    Parameters
    ----------
    module : str or None
        Optional module name, for example 'BrightPoints'. Case is ignored.
    task : str or None
        Optional routine name, for example 'analyse'. Requires module.
        In terminal mode, supplying both names prints complete guidance without prompts.
    interface : {'auto', 'terminal', 'notebook'}
        Auto uses dropdowns in Jupyter kernels, including VS Code notebooks,
        and numbered menus elsewhere. Dropdowns require the guide extra.

    Returns
    -------
    None
        Guidance is displayed in the current terminal or notebook.

    Notes
    -----
    No analysis is executed. Docs: https://lib.WaLSA.tools/getting-started/interactive-guide/
    """
    if interface not in {'auto', 'terminal', 'notebook'}:
        raise ValueError("interface must be 'auto', 'terminal' or 'notebook'")
    if task is not None and module is None:
        raise ValueError('Specify module when selecting a task')
    selected = _module(module) if module is not None else None
    if task is not None:
        _entry(selected, task)
    if interface == 'auto':
        try:
            from IPython import get_ipython
            shell = get_ipython()
        except ImportError:
            shell = None
        interface = 'notebook' if shell is not None and shell.__class__.__name__ == 'ZMQInteractiveShell' else 'terminal'
    if interface == 'notebook':
        _notebook(selected, task)
    else:
        _terminal(selected, task)


def main(argv=None):
    """Open the terminal guide, or print complete help for a selected routine."""
    parser = argparse.ArgumentParser(description='Browse WaLSAlib calling sequences and parameter defaults.')
    parser.add_argument('module', nargs='?', help='optional module name')
    parser.add_argument('task', nargs='?', help='optional routine name; prints complete help without prompts')
    args = parser.parse_args(argv)
    try:
        guide(args.module, args.task, interface='terminal')
    except ValueError as exc:
        parser.error(str(exc))
    return 0


if __name__ == '__main__':
    sys.exit(main())
