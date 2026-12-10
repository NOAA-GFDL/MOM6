.. _Vertical_Reconstruction:

Vertical Reconstruction
=======================

.. _section_vertical_reconstruction:

Vertical Reconstruction Methods
-------------------------------

Within the ALE or Lagrangian Remap Method (LRM), the structure of fields within cells (or layers in the case of MOM6) are reconstructed from the resolved cell means (i.e. the model variables). The most widely used reconstructions use a piecewise polynomial representation for the reconstruction within each cell. The simplest of these is the Piecewise Constant Method (PCM) which simply uses the cell mean value as a constant value throughout the cell. The reconstructed fields may be discontinuous across cell boundaries, which is inherently the case for PCM. PCM is a first order method and considered too diffusive for ALE, although it is the implicit representation in the traditional “layered” mode. A second order reconstruction if the Piecewise Linear Method (PLM) of Van Leer, 1977 :cite:`van_leer_1977`. Higher order reconstructions are the Piecwise Parabloic Method (PPM) of Colella and Woodward, 1984 :cite:`colella1984`, and the Piecwise Quartic Method (PQM) of White and Adcroft, 2008 :cite:`white2008`.

.. _section_vertical_reconstruction_implementation:

Implementation
--------------

The original implementations of vertical reconstructions are available in the ``src/ALE`` directory via modules such as plm_functions, ppm_functions, regrid_edge_values, etc. These versions were used in OM4 :cite:`Adcroft2019` but later found to have inaccuracies with regard to round-off errors that could lead to non-monotonic behaviors. A revision of the schemes was made available after comparing and porting from Hycom and are available via modules such as mom_hybgen_remap. A recent refactoring of reconstructions for remapping was implemented via classes derived from the recon1d_type (also in ``src/ALE`` directory).

The following table summarizes the OM4-era and Hycom-ported methods and routines, all selected by the runtime parameter ``REMAPPING_SCHEME``. The branch points (``select case``) in the code are in mom_remapping::build_reconstructions_1d().

.. list-table::
   :header-rows: 1

   * - REMAPPING_SCHEME
     - Description
     - Functions invoked (from MOM_remapping::build_reconstructions_1d())
   * - PCM
     - Piecewise Constant Method
     - pcm_functions::pcm_reconstruction()
   * - PLM
     - Monotonized Piecewise Linear Method :cite:`white2008`
     - plm_functions::plm_reconstruction() (calls plm_functions::plm_slope_wa() and plm_functions::plm_monotonized_slope()) (opt. plm_functions::plm_boundary_extrapolation())
   * - PLM_HYBGEN
     - Piecewise Linear Method, ported from Hycom :cite:`colella1984`
     - mom_hybgen_remap::hybgen_plm_coefs() (opt. plm_functions::plm_boundary_extrapolation())
   * - PPM_H4
     - Piecewise Parabolic Method with explicit 4th order edge values :cite:`white2008`
     - regrid_edge_values::edge_values_explicit_h4() ppm_functions::ppm_reconstruction() (opt. ppm_functions::ppm_boundary_extrapolation())
   * - PPM_IH4
     - Piecewise Parabolic Method with implicit 4th order edge values :cite:`white2008`
     - regrid_edge_values::edge_values_implicit_h4() ppm_functions::ppm_reconstruction() (opt. ppm_functions::ppm_boundary_extrapolation())
   * - PPM_HYBGEN
     - Piecewise Parabolic Method with quasi-4th order edge values using PLM :cite:`colella1984`
     - mom_hybgen_remap::hybgen_ppm_coefs() (opt. ppm_functions::ppm_boundary_extrapolation())
   * - PPM_CW
     - Piecewise Parabolic Method :cite:`colella1984` (equivalent to PPM_HYBGEN except where adjacent layers are vanished)
     - regrid_edge_values::edge_values_explicit_h4cw() ppm_functions::ppm_monotonicity() ppm_functions::ppm_reconstruction() (calls ppm_functions::ppm_limiter_standard()) (opt. ppm_functions::ppm_boundary_extrapolation())
   * - WENO_HYBGEN
     - Piecewise Parabolic Method with WENO edge values, ported from Hycom
     - mom_hybgen_remap::hybgen_weno_coefs() ppm_functions::ppm_reconstruction() (calls ppm_functions::ppm_limiter_standard()) (opt. ppm_functions::ppm_boundary_extrapolation())
   * - PQM_IH4IH3
     - Piecewise Quartic Method with implicit quasi-4th order edge values and 3rd order edge slopes :cite:`white2008`
     - regrid_edge_values::edge_values_implicit_h4() regrid_edge_values::edge_slopes_implicit_h3() pqm_functions::pqm_reconstruction() (calls pqm_functions::pqm_limiter()) (opt. pqm_functions::pqm_boundary_extrapolation_v1())
   * - PQM_IH6IH5
     - Piecewise Quartic Method with implicit quasi-6th order edge values and 5rd order edge slopes :cite:`white2008`
     - regrid_edge_values::edge_values_implicit_h6() regrid_edge_values::edge_slopes_implicit_h5() pqm_functions::pqm_reconstruction() (calls pqm_functions::pqm_limiter()) (opt. pqm_functions::pqm_boundary_extrapolation_v1())


The following table summarizes the newly refactored methods based on the class recon1d_type::recon1d. These are also controlled by the runtime parameter ``REMAPPING_SCHEME`` but the branch point is in the form of a type allocation in recon1d_factory::new_recon1d().

.. list-table::
   :header-rows: 1

   * - REMAPPING_SCHEME
     - Description
     - Module
   * - C_PCM
     - Piecewise Constant Method (equivalent to PCM)
     - :api:`recon1d_pcm`
   * - C_PLM_CW
     - Piecewise Linear Method (faithful to Colella and Woodward :cite:`colella1984`)
     - :api:`recon1d_plm_cw`
   * - C_PLM_HYBGEN
     - PLM ported from Hycom, with reflection symmetric evaluation
     - :api:`recon1d_plm_hybgen`
   * - C_PLM_HYBGEN_POLY
     - PLM ported from Hycom (equivalent to PLM_HYBGEN)
     - :api:`recon1d_plm_hybgen_poly`
   * - C_MPLM_WA
     - Monotonized Piecewise Linear Method (faithful to White and Adcroft :cite:`white2008`)
     - :api:`recon1d_mplm_wa`
   * - C_MPLM_WA_POLY
     - MPLM using polynomial representation (equivalent to PLM)
     - :api:`recon1d_mplm_wa_poly`
   * - C_EMPLM_WA
     - Boundary extrapolation of MPLM_WA (faithful to White and Adcroft :cite:`white2008`)
     - :api:`recon1d_emplm_wa`
   * - C_EMPLM_WA_POLY
     - Boundary extrapolation of MPLM using polynomial representation (equivalent to PLM with boundary extrapolation)
     - :api:`recon1d_emplm_wa_poly`
   * - C_PLM_CWK
     - Piecewise Linear Method in index space (grid independent)
     - :api:`recon1d_plm_cwk`
   * - C_MPLM_CWK
     - Monotonized Piecewise Linear Method in index space (grid independent)
     - :api:`recon1d_mplm_cwk`
   * - C_EMPLM_CWK
     - Boundary extrapolation of Monotonized Piecewise Linear Method in index space (grid independent)
     - :api:`recon1d_emplm_cwk`
   * - C_PPM_CW
     - Piecewise Parabolic Method (faithful to Colella and Woodward :cite:`colella1984`)
     - :api:`recon1d_ppm_cw`
   * - C_PPM_HYBGEN
     - PPM following hybgen, with reflection symmetric evaluation
     - :api:`recon1d_ppm_hybgen`
   * - C_PPM_HYBGEN_V1
     - PPM (equivalent to PPM_HYBGEN)
     - :api:`recon1d_ppm_hybgen_v1`
   * - C_PPM_H4_2018
     - (equivalent to PPM_H4 with answers circa 2018)
     - :api:`recon1d_ppm_h4_2018`
   * - C_PPM_H4_2019
     - (equivalent to PPM_H4 with answers post 2019)
     - :api:`recon1d_ppm_h4_2019`
   * - C_EPPM_H4_2018
     - (equivalent to PPM_H4 with boundary extrapolation and answers circa 2018)
     - :api:`recon1d_eppm_h4_2018`
   * - C_EPPM_H4_2019
     - (equivalent to PPM_H4 with boundary extrapolation and answers post 2019)
     - :api:`recon1d_eppm_h4_2019`
   * - C_PPM_CWK
     - Piecewise Parabolic Method in index space (grid independent)
     - :api:`recon1d_ppm_cwk`
   * - C_EPPM_CWK
     - Boundary extrapolation of Piecewise Parabolic Method in index space (grid independent)
     - :api:`recon1d_eppm_cwk`
   * - C_PLM_WLS
     - Piecewise Linear Method using weighted conservative least squares
     - :api:`recon1d_plm_wls`


Some of these schemes reproduce an OM4-era scheme bitwise, so that a configuration can change ``REMAPPING_SCHEME`` from the OM4-era name to the class-based name without changing answers:

.. list-table::
   :header-rows: 1

   * - OM4-era REMAPPING_SCHEME
     - Class-based REMAPPING_SCHEME
   * - PCM
     - C_PCM
   * - PLM
     - C_MPLM_WA_POLY
   * - PLM_HYBGEN
     - C_PLM_HYBGEN_POLY
   * - PPM_H4
     - C_PPM_H4_2019 (or C_PPM_H4_2018 for ``REMAPPING_ANSWER_DATE`` < 20190101)
   * - PPM_HYBGEN
     - C_PPM_HYBGEN_V1

These schemes, and C_EMPLM_WA_POLY, C_EPPM_H4_2019 and C_EPPM_H4_2018, follow the OM4-era remapping options ``REMAPPING_USE_OM4_SUBCELLS`` and ``REMAP_BOUND_INTERMEDIATE_VALUES``, and the schemes in the table above other than C_PCM also follow ``REMAP_BOUNDARY_EXTRAP`` (and ``INIT_BOUNDARY_EXTRAP``) by using the class that extrapolates in the first and last cells, i.e. :api:`recon1d_emplm_wa_poly` for C_MPLM_WA_POLY, :api:`recon1d_eplm_hybgen_poly` for C_PLM_HYBGEN_POLY, :api:`recon1d_eppm_h4_2019` or :api:`recon1d_eppm_h4_2018` for C_PPM_H4_2019 or C_PPM_H4_2018, and :api:`recon1d_eppm_hybgen_v1` for C_PPM_HYBGEN_V1.

As the OM4-era schemes do, they use :api:`recon1d_mplm_wa_poly` (or :api:`recon1d_emplm_wa_poly` with extrapolation) for columns of three or fewer cells, and C_PPM_HYBGEN_V1 uses :api:`recon1d_ppm_h4_2019` or :api:`recon1d_ppm_h4_2018` (or their extrapolating versions) for columns of four cells.

The other class-based schemes do not use these options, which are not read if neither the tracer nor the velocity remapping scheme uses them.

The classes are related by inheritance as follows, where each class extends the one above it to which it is connected, and ``*`` marks the classes that reproduce an OM4-era scheme. The abstract classes recon1d_plm::plm and recon1d_ppm::ppm hold the edge values and checks common to the PLM and PPM classes.

.. code-block:: text

   Recon1d (abstract)
   ├── PCM                               *
   ├── PLM (abstract)
   │   ├── PLM_CW
   │   │   ├── MPLM_WA
   │   │   │   ├── EMPLM_WA
   │   │   │   └── MPLM_WA_poly          *
   │   │   │       └── EMPLM_WA_poly     *
   │   │   └── PLM_CWK
   │   │       └── MPLM_CWK
   │   │           └── EMPLM_CWK
   │   ├── PLM_hybgen
   │   │   └── PLM_hybgen_poly           *
   │   │       └── EPLM_hybgen_poly      *
   │   └── PLM_WLS
   └── PPM (abstract)
       ├── PPM_CW
       │   ├── PPM_hybgen
       │   └── PPM_hybgen_v1             *
       │       └── EPPM_hybgen_v1        *
       ├── PPM_CWK
       │   └── EPPM_CWK
       └── PPM_H4_2019                   *
           ├── EPPM_H4_2019              *
           │   └── EPPM_H4_2018          *
           └── PPM_H4_2018               *

Each class is in the module of the same name prefixed with ``recon1d_``, e.g. PPM_CW is in :api:`recon1d_ppm_cw`, except Recon1d which is in :api:`recon1d_type`.


The motivation for some of the class-based schemes was to recover certain numerical or computational properties, summarized in the next table.

.. list-table::
   :header-rows: 1

   * - REMAPPING_SCHEME
     - Representation
     - Globally monotonic
     - Consistent
     - Grid dependent
     - Uniform test
   * - PCM
     - Single scalar
     - Yes
     - Yes
     - No
     - Pass
   * - PLM
     - Polynomial
     - Forced
     -
     - Yes
     - Fail
   * - PLM_HYBGEN
     - Polynomial
     - No
     -
     - Yes
     - Fail
   * - PPM_H4
     - Edge values
     -
     -
     - Yes
     - Fail
   * - PPM_IH4
     - Edge values
     -
     -
     - Yes
     - Fail
   * - PPM_HYBGEN
     - Edge values
     -
     -
     - Yes
     - Fail
   * - PPM_CW
     - Edge values
     -
     -
     - Yes
     - Fail
   * - WENO_HYBGEN
     - Edge values
     -
     -
     - Yes
     - Fail
   * - PQM_IH4IH3
     - Polynomial
     -
     -
     - Yes
     - Fail
   * - PQM_IH6IH5
     - Polynomial
     -
     -
     - Yes
     - Fail
   * - C_PCM
     - Single scalar
     - Yes
     - Yes
     - No
     - Pass
   * - C_PLM_CW
     - Edge values
     - No
     - Yes
     - Yes
     - Pass
   * - C_PLM_HYBGEN
     - Edge values
     - No
     - Yes
     - Yes
     - Pass
   * - C_PLM_HYBGEN_POLY
     - Edge values
     - No
     - Yes
     - Yes
     - Pass
   * - C_MPLM_WA
     - Edge values
     - Yes
     - No
     - Yes
     - Pass
   * - C_MPLM_WA_POLY
     - Polynomial
     - Yes
     - -
     - Yes
     - Pass
   * - C_EMPLM_WA
     - Edge values
     - Yes
     - No
     - Yes
     - Pass
   * - C_EMPLM_WA_POLY
     - Polynomial
     - No
     -
     - Yes
     - Fail
   * - C_PLM_CWK
     - Edge values
     - Yes
     - Yes
     - No
     - Pass
   * - C_MPLM_CWK
     - Edge values
     - Yes
     - Yes
     - No
     - Pass
   * - C_EMPLM_CWK
     - Edge values
     - Yes
     - Yes
     - No
     - Pass
   * - C_PPM_CW
     - Edge values
     - Yes
     - Yes
     - Yes
     - Pass
   * - C_PPM_HYBGEN
     - Edge values
     - - forced
     - Yes
     - Yes
     - Pass
   * - C_PPM_HYBGEN_V1
     - Edge values
     - - forced
     - Yes
     - Yes
     - Pass
   * - C_PPM_H4_2018
     - Edge values
     - - forced
     -
     - Yes
     - Pass
   * - C_PPM_H4_2019
     - Edge values
     - - forced
     - Yes
     - Yes
     - Pass
   * - C_PPM_CWK
     - Edge values
     - Yes
     - Yes
     - No
     - Pass
   * - C_EPPM_CWK
     - Edge values
     - Yes
     - Yes
     - No
     - Pass


The OM4-era schemes calculate values via the function polynomial_functions::average_value_ppoly() which uses reconstructions stored as the corresponding polynomial coefficients for PLM and PQM, but uses edge values for PPM. The newer class-based schemes use edge values to store the reconstructions for all schemes (except where replicating the OM4-era schemes).
