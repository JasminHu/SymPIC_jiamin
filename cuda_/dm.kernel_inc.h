typedef struct { 
	cuda_pscmc_env *  pe ;

	cuda_pscmc_mem *  phi_out ;

	cuda_pscmc_mem *  phi_in ;

	cuda_pscmc_mem *  phi_1 ;

	cuda_pscmc_mem *  A1 ;

	cuda_pscmc_mem *  A2 ;

	cuda_pscmc_mem *  A3 ;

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

	cuda_pscmc_mem *  num_ele_A1 ;

	cuda_pscmc_mem *  DT ;

	cuda_pscmc_mem *  M ;

	cuda_pscmc_mem *  Q ;

	cuda_pscmc_mem *  DM_A ;

} cuda_dm_1st_eqn_right_struct;
typedef struct { 
	cuda_pscmc_env *  pe ;

	cuda_pscmc_mem *  phi_out ;

	cuda_pscmc_mem *  phi_in ;

	cuda_pscmc_mem *  phi_1 ;

	cuda_pscmc_mem *  A1 ;

	cuda_pscmc_mem *  A2 ;

	cuda_pscmc_mem *  A3 ;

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

	cuda_pscmc_mem *  num_ele_A1 ;

	cuda_pscmc_mem *  DT ;

	cuda_pscmc_mem *  M ;

	cuda_pscmc_mem *  Q ;

	cuda_pscmc_mem *  DM_A ;

} cuda_dm_1st_eqn_core_struct;
typedef struct { 
	cuda_pscmc_env *  pe ;

	cuda_pscmc_mem *  phi_out ;

	cuda_pscmc_mem *  phi_in ;

	cuda_pscmc_mem *  phi_1 ;

	cuda_pscmc_mem *  A1 ;

	cuda_pscmc_mem *  A2 ;

	cuda_pscmc_mem *  A3 ;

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

	cuda_pscmc_mem *  num_ele_A1 ;

	cuda_pscmc_mem *  DT ;

	cuda_pscmc_mem *  M ;

	cuda_pscmc_mem *  Q ;

	cuda_pscmc_mem *  DM_A ;

} cuda_dm_1st_eqn_fdtd_struct;
