ELEC 442 Assignment 5

ELEC442_A5_Report.pdf      one-page observations

simulink/                  one model per scenario (Run logs x_log, u_log, ... to out)
  Q1a_openloop.slx           Q1(a) x(0)=0, u=0                          30 s
  Q1b_openloop_friction.slx  Q1(b) as (a) + friction tau = -0.5 qdot    30 s
  Q2a_PD_gravity.slx         Q2(a) PD + gravity                         15 s
  Q2b_stiffness_Kp1.slx      Q2(b) stiffness, Kp = diag[1,1]            15 s
  Q2b_stiffness_Kp2.slx      Q2(b) stiffness, Kp = diag[0.2,1]          15 s
  Q2b_stiffness_Kp3.slx      Q2(b) stiffness, Kp = diag[1,0.2]          15 s
  The "RR Robot" block is the provided RR_planar.slx model; x(0) is set in
  its two integrators.

figures/                   .fig + .png for each scenario, plus
  Q1_solver_check          Q1(a) re-run with other solvers (energy drift)
  Q2_path_comparison       all four Q2 controllers on one plot

matlab/
  build_A5_models.m        builds the .slx files
  run_A5_all.m             runs everything, makes the figures
  A5_session.txt           session output (diary)

report_src/                HTML source of the PDF; edit, then run make_pdf.cmd

Note: the assignment says "3 for open-loop" but lists only (a) and (b), and
3 + 1 + 3 does not equal the stated 6 scenarios, so 2 open-loop models are given.
