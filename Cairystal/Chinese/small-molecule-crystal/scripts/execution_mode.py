"""Validate explicit workflow fields retained for existing standard configurations."""

def mode(value='standard'):
    if value != 'standard':
        raise ValueError("This release supports the standard workflow only. Resume an existing job with its pinned release.")
    return value


def options(config):
    return dict(config, execution_mode=mode(config.get('execution_mode', 'standard')))
