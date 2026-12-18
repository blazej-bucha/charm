.. _c_api:

=============
CHarm (C API)
=============

This chapter documents the C interface.

CHarm is divided into several modules, comprising functions
with conceptually similar tasks, such as spherical harmonic analysis or
spherical harmonic synthesis.  Each module has its own subdirectory inside the
``src`` directory, where the source files are stored.

Next follows the documentation of the CHarm modules in double precision.  There
are only a few easy-to-remember systematic differences in CHarm's API when
working in single or quadruple precision, so separate documentations are
omitted.  The list of the differences is given in
:ref:`CHarm_in_single_and_quad_precision`.

.. list-table::
   :header-rows: 1

   * - Module
     - Description
   * - :doc:`charm_shc </api-c-shc>`
     - Spherical harmonic coefficients
   * - :doc:`charm_crd </api-c-crd>`
     - Coordinates of evaluation points and cells
   * - :doc:`charm_shs </api-c-shs>`
     - Spherical harmonic synthesis
   * - :doc:`charm_sha </api-c-sha>`
     - Spherical harmonic analysis
   * - :doc:`charm_gfm </api-c-gfm>`
     - Gravity-forward modelling
   * - :doc:`charm_leg </api-c-leg>`
     - Legendre functions
   * - :doc:`charm_integ </api-c-integ>`
     - Integrals
   * - :doc:`charm_misc </api-c-misc>`
     - Miscellaneous
   * - :doc:`charm_err </api-c-err>`
     - Error handling
   * - :doc:`charm_mpi </api-c-mpi>`
     - Distributed computing with MPI
   * - :doc:`charm_glob </api-c-glob>`
     - Global variables
   * - :doc:`charm </api-c-charm>`
     - All modules under a single header file

.. toctree::
   :maxdepth: 1
   :hidden:

   api-c-shc
   api-c-crd
   api-c-shs
   api-c-sha
   api-c-gfm
   api-c-leg
   api-c-integ
   api-c-misc
   api-c-err
   api-c-mpi
   api-c-glob
   api-c-charm
