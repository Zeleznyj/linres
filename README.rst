See the `wiki <https://github.com/Zeleznyj/linres/wiki>`_ for description of the code.

Models (``model.model_type`` in the json input):

- ``wann``: Wannier90 ``_hr.dat`` (``wann_model.f90``)
- ``tb``, ``Rashba``: tight-binding and Rashba models
- ``fplo``: FPLO Wannier functions (``fplo_model.f90``)
- ``openmx``: OpenMX closest Wannier functions (`wiki: openmx_model <https://github.com/Zeleznyj/linres/wiki/openmx_model>`__)
- ``openmx_pao``: OpenMX non-orthogonal PAO basis, from the ``.scfout`` file (`wiki: OpenMX_PAO <https://github.com/Zeleznyj/linres/wiki/OpenMX_PAO>`__)

Adaptive integration
--------------------

By default the integration uses the uniform ``nk`` grid. For smooth integrands (broadening
larger than roughly the band velocity times the k-spacing) it converges exponentially and is the
best choice. For small broadenings the interband formulas (11, 12, 101-104) have localized hot
spots, and the grid can be refined where it matters by adding::

    "calculation": {
        "nk": 72,
        "adaptive": { "tol": 1e-3 }
    }

``nk`` (even) is the starting grid; it still has to resolve the bands roughly. Options:

- ``tol``: relative tolerance (default 1e-3). The error control is statistical, the true error can
  be several times larger.
- ``max_level``: maximum number of refinement levels, each halves the k-spacing (default 5).
  ``0`` gives the uniform grid, together with its difference from the ``nk/2`` grid.
- ``max_kpts``: limit for the number of k-points (default 30 times the ``nk`` grid, -1: no limit).
- ``formulas``: formulas whose errors control the refinement, default the interband ones. The
  others are evaluated on the same points. For the Fermi surface formulas (1, 2, 3, 21-23) refinement
  is not better than a denser uniform grid.

See ``k_adaptive.f90`` for the method.
