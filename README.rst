See the `wiki <https://bitbucket.org/zeleznyj/wannier-linear-response/wiki/Home>`_ for description of the code.

Models (``model.model_type`` in the json input):

- ``wann``: Wannier90 ``_hr.dat`` (``wann_model.f90``)
- ``tb``, ``Rashba``: tight-binding and Rashba models
- ``fplo``: FPLO Wannier functions (``fplo_model.f90``)
- ``openmx``: OpenMX closest Wannier functions (``OPENMX.md``)
- ``openmx_pao``: OpenMX non-orthogonal PAO basis, from the ``.scfout`` file (``docs/openmx/openmx_pao_model.md``)
