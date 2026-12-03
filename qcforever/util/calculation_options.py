"""Tokenization and per-state optimization options for QCforever backends."""

import re


def requires_hessian(*fc_controls):
    """Does any optimization explicitly compute, rather than read, a Hessian?"""
    return any(re.search(r'\b(?:calcfc|calcall|recalcfc)\b', str(control), re.I)
               for control in fc_controls)


def split_options(text):
    """Keep recognized parenthesized option groups together, including spaces.

    Spectrum paths and all other existing scalar tokens retain their spelling.
    The caller expands optconf first.
    """
    result = []
    position = 0
    while position < len(text):
        if text[position].isspace():
            position += 1
            continue
        start = position
        group = re.match(r'(fluor|tadf|opt|cden|dipole|uv)\s*=\s*\(', text[start:], re.I)
        if group:
            opening = start + group.end() - 1
            position, depth = opening + 1, 1
            while position < len(text) and depth:
                depth += (text[position] == '(') - (text[position] == ')')
                position += 1
            if depth or (position < len(text) and not text[position].isspace()):
                raise ValueError(f'Malformed {group[1]} group: check parentheses and spaces between options')
            result.append(group[1].lower() + '=' + text[opening:position])
        else:
            while position < len(text) and not text[position].isspace():
                position += 1
            result.append(text[start:position])
    return result


def parse_uv(token):
    """Read the UV reference spectrum and optional ground-geometry NAC flag."""
    _, equal, argument = token.partition('=')
    if not equal:
        return '', False
    if not argument.startswith('('):
        return argument, False
    if not argument.endswith(')'):
        raise ValueError('Use uv=(nac) or uv=(ref=PATH, nac)')
    fields = {}
    for item in argument[1:-1].split(','):
        key, sep, value = (part.strip() for part in item.partition('='))
        key = key.lower()
        if key in fields or not ((key == 'nac' and not sep) or (key == 'ref' and sep and value)):
            raise ValueError('Use uv=(nac) or uv=(ref=PATH, nac)')
        fields[key] = value
    return fields.get('ref', ''), 'nac' in fields


def cden_fukui(token):
    """Validate a cden option and return whether it requests Fukui indices."""
    _, separator, argument = token.partition('=')
    if not separator:
        return False
    if not re.fullmatch(r'\(\s*fukui\s*\)', argument, re.I):
        raise ValueError('Use cden or cden=(fukui)')
    return True


def parse_excited_dipole(token):
    """Read the target singlet root and geometry for a Gaussian dipole job."""
    match = re.fullmatch(r'dipole=\(([^()]*)\)', token, re.I)
    if not match:
        raise ValueError('Use dipole=(state=1, geom=input) or dipole=(state=1, geom=fluor)')
    fields = {}
    for item in match[1].lower().split(','):
        key, _, value = (part.strip() for part in item.partition('='))
        if key not in ('state', 'geom') or not value or key in fields:
            raise ValueError('Specify state and geom at most once in dipole=(...)')
        fields[key] = value
    state = fields.get('state', '1')
    geometry = fields.get('geom', 'input')
    if not re.fullmatch(r'[1-9]\d*', state):
        raise ValueError('Excited dipole state must be a positive integer')
    if geometry not in ('input', 'fluor'):
        raise ValueError('Excited dipole geom must be input or fluor')
    return int(state), geometry


def _force_constants(value, backend, option):
    fc = value.lower()
    choices = {'default': '', 'none': '', 'calcfc': 'CalcFC', 'calcall': 'CalcAll',
               'readfc': 'ReadFC', 'rcfc': 'RCFC'}
    if fc in choices:
        fc = choices[fc]
    elif re.fullmatch(r'recalcfc\s*=\s*[1-9]\d*', fc):
        fc = 'RecalcFC=' + fc.split('=', 1)[1].strip()
    else:
        raise ValueError(f'Unsupported {option} FC value: {value}; '
                         'use CalcFC, CalcAll, ReadFC, RCFC, RecalcFC=N, default or none')
    if fc == 'RCFC' and backend != 'gaussian':
        raise ValueError(f'{backend} does not support Gaussian RCFC; use ReadFC')
    return fc


def parse_excited_optimization(token, backend='gaussian'):
    """Read per-state optimization controls and optional fluorescence properties."""
    key, separator, argument = token.partition('=')
    key = key.strip().lower()
    if key not in ('fluor', 'tadf'):
        raise ValueError('Expected fluor or tadf optimization options')
    values = {}
    if separator:
        argument = argument.strip()
        if argument.startswith('(') and argument.endswith(')'):
            body = argument[1:-1].strip()
            for item in body.split(',') if body else []:
                field, equal, value = item.partition('=')
                field, value = field.strip().lower(), value.strip()
                if field in values:
                    raise ValueError(f'Duplicate {key} field: {field}')
                if field == 'nac':
                    if equal or key != 'fluor' or backend not in ('gaussian', 'orca'):
                        raise ValueError('Use bare nac in fluor=(...) with Gaussian or ORCA')
                    values['nac'] = True
                elif field in ('freq', 'stable'):
                    if equal or key != 'fluor':
                        raise ValueError(f'Use bare {field} in fluor=(...)')
                    values[field] = True
                elif equal and value and field in ('fc', 'state'):
                    values[field] = value
                else:
                    raise ValueError(f'Invalid field in {key}=(...): {item.strip()}')
        else:
            values['state'] = argument
    state_text = values.get('state', '1')
    if not re.fullmatch(r'[+-]?\d+', state_text):
        raise ValueError(f'{key} state must be an integer')
    state = int(state_text)
    allow_auto = backend == 'gaussian' and key == 'fluor'
    if state < 1 and not (allow_auto and state == -1):
        raise ValueError(f'{key} state must be positive' + (' or -1 (brightest state)' if allow_auto else ''))
    fc = _force_constants(values.get('fc', 'default'), backend, key)
    spec = {'state': state, 'fc': fc}
    for flag in ('nac', 'freq', 'stable'):
        if flag in values:
            spec[flag] = True
    return spec


def gaussian_optimization(argument):
    """Translate a portable FC field to the native Gaussian Opt control."""
    body = argument.strip()
    if body.startswith('(') and body.endswith(')'):
        body = body[1:-1]
    fields = body.split(',')
    explicit = []
    for i, field in enumerate(fields):
        key, sep, value = field.partition('=')
        if sep and key.strip().lower() == 'fc':
            explicit.append((i, value.strip()))
    if not explicit:
        return body
    if len(explicit) > 1 or any(re.fullmatch(
            r'(?:CalcFC|CalcAll|CalcHFFC|ReadFC|RCFC|ReadCartesianFC|RecalcFC\s*=.*)',
            field.strip(), re.I) for field in fields):
        raise ValueError('Specify ground-state FC only once')
    index, value = explicit[0]
    fields[index] = _force_constants(value, 'gaussian', 'opt')
    return ', '.join(field.strip() for field in fields if field.strip())


def ground_optimization(argument, backend):
    """Native convergence level plus portable Hessian controls for opt=... ."""
    level, fc = 'normal', ''
    seen_level, seen_fc = False, False
    body = argument.strip().strip('()')
    for item in body.split(',') if body else []:
        item = item.strip()
        if item.lower() in ('normal', 'loose', 'tight', 'verytight'):
            if seen_level:
                raise ValueError('Specify optimization convergence only once')
            seen_level = True
            if backend == 'gamess':
                if item.lower() not in ('normal', 'tight'):
                    raise ValueError('GAMESS opt supports FC controls and normal or tight convergence')
                # GAMESS input already uses the tight threshold OPTTOL=1.0E-5.
            else:
                level = item.lower()
        else:
            key, sep, value = item.partition('=')
            if sep and key.strip().lower() == 'fc':
                item = value.strip()
            if seen_fc:
                raise ValueError('Specify ground-state FC only once')
            seen_fc = True
            fc = _force_constants(item, backend, 'opt')
    return level, fc


def excited_options(tokens, backend='gaussian'):
    """Validate once and keep explicit fluor/tadf adjacent in S/T order."""
    specs, excited = {}, []
    first = None
    remaining = []
    for token in tokens:
        key = token.partition('=')[0].lower()
        if key in ('fluor', 'tadf'):
            if key in specs:
                raise ValueError(f'Specify {key} only once')
            specs[key] = parse_excited_optimization(token, backend)
            excited.append((key, token))
            if first is None:
                first = len(remaining)
        else:
            remaining.append(token)
    if first is not None:
        remaining[first:first] = [token for key in ('fluor', 'tadf') for k, token in excited if k == key]
    return remaining, specs
