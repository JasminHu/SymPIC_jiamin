typedef struct { 
	cuda_pscmc_env *  pe ;

	cuda_pscmc_mem *  out_vA ;

	cuda_pscmc_mem *  alpha_beta_new ;

	cuda_pscmc_mem *  alpha_beta ;

	cuda_pscmc_mem *  rho_s_vx ;

	cuda_pscmc_mem *  vA ;

	cuda_pscmc_mem *  vAzero ;

	cuda_pscmc_mem *  y_cpu_core ;

	cuda_pscmc_mem *  numvec ;

	cuda_pscmc_mem *  XLEN ;

	cuda_pscmc_mem *  YLEN ;

	cuda_pscmc_mem *  ZLEN ;

	cuda_pscmc_mem *  ovlp ;

	cuda_pscmc_mem *  xblock ;

	cuda_pscmc_mem *  yblock ;

	cuda_pscmc_mem *  zblock ;

	cuda_pscmc_mem *  num_ele ;

	cuda_pscmc_mem *  num_ele_rho_s_vx ;

	cuda_pscmc_mem *  num_ele_vA ;

	cuda_pscmc_mem *  num_ele_alpha_beta ;

	cuda_pscmc_mem *  QM0 ;

	cuda_pscmc_mem *  U0 ;

	cuda_pscmc_mem *  DX ;

	cuda_pscmc_mem *  DY ;

	cuda_pscmc_mem *  DZ ;

	cuda_pscmc_mem *  DT ;

} cuda_hydro_push_vA_struct;
typedef struct { 
	cuda_pscmc_env *  pe ;

	cuda_pscmc_mem *  out_alpha_beta ;

	cuda_pscmc_mem *  alpha_beta_new ;

	cuda_pscmc_mem *  alpha_beta ;

	cuda_pscmc_mem *  rho_s_vx ;

	cuda_pscmc_mem *  vA ;

	cuda_pscmc_mem *  vAzero ;

	cuda_pscmc_mem *  y_cpu_core ;

	cuda_pscmc_mem *  numvec ;

	cuda_pscmc_mem *  XLEN ;

	cuda_pscmc_mem *  YLEN ;

	cuda_pscmc_mem *  ZLEN ;

	cuda_pscmc_mem *  ovlp ;

	cuda_pscmc_mem *  xblock ;

	cuda_pscmc_mem *  yblock ;

	cuda_pscmc_mem *  zblock ;

	cuda_pscmc_mem *  num_ele ;

	cuda_pscmc_mem *  num_ele_rho_s_vx ;

	cuda_pscmc_mem *  num_ele_vA ;

	cuda_pscmc_mem *  num_ele_alpha_beta ;

	cuda_pscmc_mem *  QM0 ;

	cuda_pscmc_mem *  U0 ;

	cuda_pscmc_mem *  DX ;

	cuda_pscmc_mem *  DY ;

	cuda_pscmc_mem *  DZ ;

	cuda_pscmc_mem *  DT ;

} cuda_hydro_push_jac_alpha_beta_struct;
typedef struct { 
	cuda_pscmc_env *  pe ;

	cuda_pscmc_mem *  out_alpha_beta ;

	cuda_pscmc_mem *  alpha_beta_new ;

	cuda_pscmc_mem *  alpha_beta ;

	cuda_pscmc_mem *  rho_s_vx ;

	cuda_pscmc_mem *  vA ;

	cuda_pscmc_mem *  vAzero ;

	cuda_pscmc_mem *  y_cpu_core ;

	cuda_pscmc_mem *  numvec ;

	cuda_pscmc_mem *  XLEN ;

	cuda_pscmc_mem *  YLEN ;

	cuda_pscmc_mem *  ZLEN ;

	cuda_pscmc_mem *  ovlp ;

	cuda_pscmc_mem *  xblock ;

	cuda_pscmc_mem *  yblock ;

	cuda_pscmc_mem *  zblock ;

	cuda_pscmc_mem *  num_ele ;

	cuda_pscmc_mem *  num_ele_rho_s_vx ;

	cuda_pscmc_mem *  num_ele_vA ;

	cuda_pscmc_mem *  num_ele_alpha_beta ;

	cuda_pscmc_mem *  QM0 ;

	cuda_pscmc_mem *  U0 ;

	cuda_pscmc_mem *  DX ;

	cuda_pscmc_mem *  DY ;

	cuda_pscmc_mem *  DZ ;

	cuda_pscmc_mem *  DT ;

} cuda_hydro_push_alpha_beta_struct;
typedef struct { 
	cuda_pscmc_env *  pe ;

	cuda_pscmc_mem *  out_rho_s_vx ;

	cuda_pscmc_mem *  alpha_beta_new ;

	cuda_pscmc_mem *  alpha_beta ;

	cuda_pscmc_mem *  rho_s_vx ;

	cuda_pscmc_mem *  vA ;

	cuda_pscmc_mem *  vAzero ;

	cuda_pscmc_mem *  y_cpu_core ;

	cuda_pscmc_mem *  numvec ;

	cuda_pscmc_mem *  XLEN ;

	cuda_pscmc_mem *  YLEN ;

	cuda_pscmc_mem *  ZLEN ;

	cuda_pscmc_mem *  ovlp ;

	cuda_pscmc_mem *  xblock ;

	cuda_pscmc_mem *  yblock ;

	cuda_pscmc_mem *  zblock ;

	cuda_pscmc_mem *  num_ele ;

	cuda_pscmc_mem *  num_ele_rho_s_vx ;

	cuda_pscmc_mem *  num_ele_vA ;

	cuda_pscmc_mem *  num_ele_alpha_beta ;

	cuda_pscmc_mem *  QM0 ;

	cuda_pscmc_mem *  U0 ;

	cuda_pscmc_mem *  DX ;

	cuda_pscmc_mem *  DY ;

	cuda_pscmc_mem *  DZ ;

	cuda_pscmc_mem *  DT ;

} cuda_hydro_push_vx_struct;
typedef struct { 
	cuda_pscmc_env *  pe ;

	cuda_pscmc_mem *  out_rho_s_vx ;

	cuda_pscmc_mem *  alpha_beta_new ;

	cuda_pscmc_mem *  alpha_beta ;

	cuda_pscmc_mem *  rho_s_vx ;

	cuda_pscmc_mem *  vA ;

	cuda_pscmc_mem *  vAzero ;

	cuda_pscmc_mem *  y_cpu_core ;

	cuda_pscmc_mem *  numvec ;

	cuda_pscmc_mem *  XLEN ;

	cuda_pscmc_mem *  YLEN ;

	cuda_pscmc_mem *  ZLEN ;

	cuda_pscmc_mem *  ovlp ;

	cuda_pscmc_mem *  xblock ;

	cuda_pscmc_mem *  yblock ;

	cuda_pscmc_mem *  zblock ;

	cuda_pscmc_mem *  num_ele ;

	cuda_pscmc_mem *  num_ele_rho_s_vx ;

	cuda_pscmc_mem *  num_ele_vA ;

	cuda_pscmc_mem *  num_ele_alpha_beta ;

	cuda_pscmc_mem *  QM0 ;

	cuda_pscmc_mem *  U0 ;

	cuda_pscmc_mem *  DX ;

	cuda_pscmc_mem *  DY ;

	cuda_pscmc_mem *  DZ ;

	cuda_pscmc_mem *  DT ;

} cuda_hydro_push_rho_s_struct;
