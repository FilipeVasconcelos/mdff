&GLOBAL
  PROJECT_NAME argon-${STAGE}
  RUN_TYPE     MD
  PRINT_LEVEL  LOW
&END GLOBAL
&MOTION
  &MD
    ENSEMBLE    NVE
    STEPS       ${NSTEPS}
    TIMESTEP    1.0                 ! fs  (mdff dt = 0.001 ps)
    TEMPERATURE 90.0                ! K
@IF ${STAGE} == equil
    TEMP_TOL    1.0E-8              ! rescale velocities at every step
@ENDIF
  &END MD
  &PRINT
    &STRESS
      &EACH
        MD 1
      &END EACH
    &END STRESS
    &TRAJECTORY  OFF
    &END TRAJECTORY
    &VELOCITIES  OFF
    &END VELOCITIES
    &RESTART_HISTORY OFF
    &END RESTART_HISTORY
  &END PRINT
&END MOTION
&FORCE_EVAL
  METHOD FIST
  STRESS_TENSOR ANALYTICAL
  &MM
    &FORCEFIELD
      SHIFT_CUTOFF .FALSE.          ! truncated, not shifted (as mdff and DL_POLY)
      &CHARGE
        ATOM   Ar
        CHARGE 0.0
      &END CHARGE
      &NONBONDED
        &LENNARD-JONES
          ATOMS   Ar Ar
          EPSILON [eV] 0.010323576
          SIGMA   [angstrom] 3.405
          RCUT    [angstrom] 8.5
        &END LENNARD-JONES
      &END NONBONDED
    &END FORCEFIELD
    &POISSON
      &EWALD
        EWALD_TYPE NONE
      &END EWALD
    &END POISSON
  &END MM
  &SUBSYS
    &CELL
      ABC 20.993868 20.993868 20.993868
    &END CELL
    &TOPOLOGY
      COORD_FILE_NAME   argon.xyz
      COORD_FILE_FORMAT XYZ
    &END TOPOLOGY
    &KIND Ar
      MASS 39.95
    &END KIND
  &END SUBSYS
&END FORCE_EVAL
