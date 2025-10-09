
# ATM sources in the CASA repository

This directory contains the source code of the ATM ("Atmospheric transmission at microwaves") library.
This is the code underlying the `atmosphere` CASA tool and is also used in the `simulator` tool:
   https://casadocs.readthedocs.io/en/stable/api/tt/casatools.atmosphere.html
   https://casadocs.readthedocs.io/en/stable/api/tt/casatools.simulator.html

The ATM sources found in the CASA repository are a copy of the upstream sources from the ALMA software
repository. The upstream ATM sources live inside the ALMA TelCal subsystem sources:
   https://bitbucket.alma.cl/projects/ALMA/repos/almasw/browse/TELCAL/TelCalResults/Libraries/ATM.
This is similar to the ASDM code that is found in the CASA repository but has its upstream sources in
that same `almasw` repository.

The usual way the ATM sources are kept in sync between the CASA source repository and the ALMA software
repository is to bring to CASA the updates from the `TelCal/.../ATM` sources whenever there are updates.
Occasionally, some change in the ATM sources originate from the CASA repository and are brought to the
upstream ATM repository (see for example CAS-13993).

In CAS tickets, the components more directly related to the ATM library are `atmosphere`, `sdatmcor`,
and the simulation components (`simalma`, `simanalyze`, `simobserve`, which use the `simulator` tool).
PlotMS and the tasks `plotbandbass` and `plotweather` also use the ATM library.
This JIRA query: https://open-jira.nrao.edu/issues/?jql=project%20%3D%20CAS%20AND%20component%20%3D%20atmosphere
can be used to find ATM related CAS tickets.

The responsibles for the TelCal repository can be reached via `ict-telcal <ict-telcal@alma.cl>`.

## Transferring the TelCal ATM sources to CASA

The sources in this directory are a copy of the upstream sources from the TelCal repository, except for
a couple of small technical details due to the different build systems used in CASA and ALMA/TelCal:

- The file extension used in the TelCal repo needs to be changed from `.cpp` to `.cc`
- The ATM include path and namespace also need to be adapted, for example with a `sed` like this:
    `sed -i -r -e 's/using namespace telcal::atm;/using namespace atm;/g' -e 's,#include "ATM([^[:space:]]+)\.h",#include <atmosphere/ATM/ATM\1.h>,g' ...`
