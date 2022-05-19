import sys

def ipython_type():
    """Is this running in a notebook or a terminal IPython shell? Returns
    'notebook' for notebook IPython shells, 'terminal' for terminal
    IPyton shells. Empty string otherwise

    """
    ret = ''

    try:
        ipyk = get_ipython()
    except NameError:
        return ret

    if 'ipykernel' in sys.modules and 'ipykernel.zmqshell' in sys.modules\
       and hasattr(ipyk, 'kernel'):
        ret = 'notebook'
    elif 'IPython' in sys.modules:
        ret = 'terminal'
    return ret

def check_in_notebook():
    """ Whether this is running in a notebook """
    return ipython_type() == 'notebook'
