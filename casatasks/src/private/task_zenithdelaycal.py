import numpy as np
from casatools import table, measures, calibrater, quanta
from casatasks import fringefit, casalog

#########################################################
# Constants and ms table buffer
#########################################################
tb_obj = table()
twopi = 2 * np.pi
nanosec = 1e-9
day = 86400
rad2deg = 180 / np.pi
lnbr = '\n'
pol_str = np.array(
    ["0", "I", "Q", "U", "V", "RR", "RL", "LR", "LL", "XX", "XY", "YX", "YY"]
)





#########################################################
# Main routine
#########################################################
def zenithdelaycal(vis):
    """
    Zenith delay and clocker error calibration
    :param vis: MS name
    :return: Output dictionary containing polynomial coefficients for
    zenith delay and clock error time variance
    """
    casalog.origin('zenithdelaycal')

    output_dict={}
    return output_dict
