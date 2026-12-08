import re


def guest_prior(values):
    """Positive chemical evidence for the *next* straight saturated C-C steps."""
    if not isinstance(values,dict):return None
    spec=values.get('guest_chain')
    if spec is not None:
        if not isinstance(spec,dict) or not isinstance(spec.get('basis'),str) or not spec['basis'].strip():
            raise ValueError('guest_chain needs the chemical basis for a saturated continuation.')
        span=spec.get('next_saturated_carbons')
        if type(span) is not int or not 1<=span<=12:
            raise ValueError('next_saturated_carbons must be an integer from 1 to 12.')
        terminal=spec.get('terminal_methyl_at_step')
        if terminal is not None and (type(terminal) is not int or not 1<=terminal<=span):
            raise ValueError('terminal_methyl_at_step must be a reachable step in the supplied topology.')
        labels=spec.get('endpoints',[])
        if not isinstance(labels,list) or not all(isinstance(k,str) and re.fullmatch(r'[a-zA-Z][a-zA-Z0-9]{0,3}',k) for k in labels):
            raise ValueError('endpoints must list current, unqualified SHELX atom labels.')
        if not labels:
            raise ValueError('Supply an endpoint for an explicit chain continuation, or a supported guest_name.')
        return {'steps':min(span,terminal or span,3),'basis':spec['basis'],'endpoints':labels,
                'terminal':terminal}
    # Recognize explicit supplied identity, not a file name or a name occurring in a negative statement.
    prior=values.get('guest_name') or values.get('chemical_prior') or ''
    if not isinstance(prior,str) or re.search(r'\b(?:no|not|without|excluded|unknown|unidentified)\s+(?:a\s+|an\s+)?(?:phytyl|guest)',prior,re.I):return None
    if re.search(r'(?:^|\bguest\s*[:=]?\s*)(?:\(E\)-)?phytyl acetate\s*(?:[.;]|$)',prior.strip(),re.I):
        return {'steps':2,'basis':'supplied phytyl acetate; initial two single C-C steps after the allylic methylene',
                'endpoints':[]}
    return None


