# Goal
Strip dependencies on casacore from the selected CASA code

# Future Goal
Create Python bindings for the selected algorithms implementation after the removal of casacore dependencies. The bindings will use
pybind11 and will be implemented in the astroviper project (https://github.com/casangi/astroviper), which cannot have a dependency on casacore.
This is out of scope for this task, but should be considered when making choices about the implementation approach.


# Read
https://casadocs.readthedocs.io/en/stable/notebooks/synthesis_imaging.html#Deconvolution-Algorithms is the documentation of the
deconvolution algorithms.
https://casadocs.readthedocs.io/en/stable/api/tt/casatasks.imaging.tclean.html#deconvolver explains how task tclean uses the
parameter deconvolver.

# Understand Environment
- Read CASA build information ​​https://open-bitbucket.nrao.edu/projects/CASA/repos/casa6/browse/casa_build_guide.md
- For Python, use version 3.12
- Use the working directory `Makefile` to build CASA
- The environment has already CASA built in it using the `make firstcasa` target from Makefile
- Run tclean units tests in a virtual environment (`test_task_tclean.py`) that use deconvolver parameter assigned to the respective value being modified here.
- Run the C++ tests before modifying the code and after to check

# Modify CASA
- Remove all casacore and non-C++23 standard library dependencies from the selected code. 
- For n-dimensional arrays make use of std::mdspan. 
- Layout must be row-major like in C++ and not follow casacore's column-major.
- Follow this order of C++ interface algorithms to modify:
   - Hogbom
      - `casa6/casatools/src/code/synthesis/ImagerObjects/SDAlgorithmHogbomClean.cc`
      - `casa6/casatools/src/code/synthesis/ImagerObjects/SDAlgorithmHogbomClean.h`
   - Adaptive Scale Clean
      - `casa6/casatools/src/code/synthesis/ImagerObjects/SDAlgorithmAAspClean.cc`
      - `casa6/casatools/src/code/synthesis/ImagerObjects/SDAlgorithmAAspClean.h`
   - Multi-Term Multi-Scale Multi-Frequency Synthesis
      - `casa6/casatools/src/code/synthesis/ImagerObjects/SDAlgorithmMSMFS.cc`
      - `casa6/casatools/src/code/synthesis/ImagerObjects/SDAlgorithmMSMFS.h`

# Test Implementation
- Write tests before making changes
- After removing dependencies, build CASA again and ensure all unit tests pass.
- As a last verification, build casatasks and make sure all `test_task_tclean.py` pass using the respective deconvolver parameter of the implementation
- Document the whole implementation in `Deconvolver-STL-Only-Implementation.md`

# Checklist
- All casacore dependencies are removed from the target files.
- CASA builds successfully
- All C++ tests pass
- All test_task_tclean.py passes (note that the full script can take more than 1 hour)
- Deconvolver-STL-Only-Implementation.md is up-to-date
