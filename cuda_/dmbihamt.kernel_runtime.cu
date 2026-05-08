#include <stdio.h>

#include <stdlib.h>

#include "local_header.h"

#include "cuda_pscmc_inc.h"

#include "dmbihamt.kernel_inc.h"

#include "dmbihamt.kernel.cu"

extern"C"{
int  cuda_dm_calc_hamt_dual_init (cuda_pscmc_env *  pe ,cuda_dm_calc_hamt_dual_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_dm_calc_hamt_dual_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_dm_calc_hamt_dual_struct ));
}
int  cuda_dm_calc_hamt_dual_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_dm_calc_hamt_dual_get_num_compute_units (cuda_dm_calc_hamt_dual_struct *  kerstr ){
	return  64 ;
}
int  cuda_dm_calc_hamt_dual_exec (cuda_dm_calc_hamt_dual_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_dm_calc_hamt_dual<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->dphi_dt_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->Y1->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
;

	}else{
			dim3  multiylen = 1 ;

(multiylen.x = 64);
(multiylen.y = 	(  scmc_internal_g_ylen / 64 )
);
	int  rest = 	(  scmc_internal_g_ylen % 64 )
 ;

	if (  	(  rest != 0 )
  ){  
			fprintf ( stderr , "Warning: if __ylen>=65536 then __ylen must be divisible by 64, __ylen=%d\n" , scmc_internal_g_ylen )
;

	}else{
		0;

	 }

	cuda_dm_calc_hamt_dual<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->dphi_dt_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->Y1->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_dm_calc_hamt_dual" )
;
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_dphi_dt_out (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->dphi_dt_out = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_phi_in (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->phi_in = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_A1 (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->A1 = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_Y1 (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Y1 = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_y_cpu_core (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_numvec (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_XLEN (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_YLEN (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_ZLEN (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_ovlp (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_xblock (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_yblock (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_zblock (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_num_ele (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_num_ele_A1 (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_A1 = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_M (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->M = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_Q (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Q = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_DM_A (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DM_A = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_DX (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DX = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_DY (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DY = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_DZ (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DZ = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_dual_scmc_set_parameter_DT (cuda_dm_calc_hamt_dual_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DT = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_init (cuda_pscmc_env *  pe ,cuda_dm_cayley_eqn_core_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_dm_cayley_eqn_core_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_dm_cayley_eqn_core_struct ));
}
int  cuda_dm_cayley_eqn_core_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_dm_cayley_eqn_core_get_num_compute_units (cuda_dm_cayley_eqn_core_struct *  kerstr ){
	return  64 ;
}
int  cuda_dm_cayley_eqn_core_exec (cuda_dm_cayley_eqn_core_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_dm_cayley_eqn_core<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->dphi_dt_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->Y1->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
;

	}else{
			dim3  multiylen = 1 ;

(multiylen.x = 64);
(multiylen.y = 	(  scmc_internal_g_ylen / 64 )
);
	int  rest = 	(  scmc_internal_g_ylen % 64 )
 ;

	if (  	(  rest != 0 )
  ){  
			fprintf ( stderr , "Warning: if __ylen>=65536 then __ylen must be divisible by 64, __ylen=%d\n" , scmc_internal_g_ylen )
;

	}else{
		0;

	 }

	cuda_dm_cayley_eqn_core<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->dphi_dt_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->Y1->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_dm_cayley_eqn_core" )
;
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_dphi_dt_out (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->dphi_dt_out = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_phi_in (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->phi_in = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_A1 (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->A1 = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_Y1 (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Y1 = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_y_cpu_core (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_numvec (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_XLEN (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_YLEN (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_ZLEN (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_ovlp (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_xblock (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_yblock (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_zblock (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_num_ele (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_num_ele_A1 (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_A1 = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_M (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->M = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_Q (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Q = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_DM_A (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DM_A = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_DX (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DX = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_DY (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DY = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_DZ (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DZ = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_core_scmc_set_parameter_DT (cuda_dm_cayley_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DT = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_init (cuda_pscmc_env *  pe ,cuda_dm_exact_eqn_m_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_dm_exact_eqn_m_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_dm_exact_eqn_m_struct ));
}
int  cuda_dm_exact_eqn_m_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_dm_exact_eqn_m_get_num_compute_units (cuda_dm_exact_eqn_m_struct *  kerstr ){
	return  64 ;
}
int  cuda_dm_exact_eqn_m_exec (cuda_dm_exact_eqn_m_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_dm_exact_eqn_m<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->dphi_dt_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->Y1->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
;

	}else{
			dim3  multiylen = 1 ;

(multiylen.x = 64);
(multiylen.y = 	(  scmc_internal_g_ylen / 64 )
);
	int  rest = 	(  scmc_internal_g_ylen % 64 )
 ;

	if (  	(  rest != 0 )
  ){  
			fprintf ( stderr , "Warning: if __ylen>=65536 then __ylen must be divisible by 64, __ylen=%d\n" , scmc_internal_g_ylen )
;

	}else{
		0;

	 }

	cuda_dm_exact_eqn_m<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->dphi_dt_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->Y1->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_dm_exact_eqn_m" )
;
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_dphi_dt_out (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->dphi_dt_out = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_phi_in (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->phi_in = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_A1 (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->A1 = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_Y1 (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Y1 = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_y_cpu_core (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_numvec (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_XLEN (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_YLEN (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_ZLEN (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_ovlp (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_xblock (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_yblock (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_zblock (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_num_ele (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_num_ele_A1 (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_A1 = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_M (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->M = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_Q (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Q = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_DM_A (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DM_A = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_DX (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DX = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_DY (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DY = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_DZ (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DZ = pm);
	return  0 ;
}
int  cuda_dm_exact_eqn_m_scmc_set_parameter_DT (cuda_dm_exact_eqn_m_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DT = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_init (cuda_pscmc_env *  pe ,cuda_dm_calc_hamt_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_dm_calc_hamt_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_dm_calc_hamt_struct ));
}
int  cuda_dm_calc_hamt_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_dm_calc_hamt_get_num_compute_units (cuda_dm_calc_hamt_struct *  kerstr ){
	return  64 ;
}
int  cuda_dm_calc_hamt_exec (cuda_dm_calc_hamt_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_dm_calc_hamt<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->dphi_dt_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->Y1->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
;

	}else{
			dim3  multiylen = 1 ;

(multiylen.x = 64);
(multiylen.y = 	(  scmc_internal_g_ylen / 64 )
);
	int  rest = 	(  scmc_internal_g_ylen % 64 )
 ;

	if (  	(  rest != 0 )
  ){  
			fprintf ( stderr , "Warning: if __ylen>=65536 then __ylen must be divisible by 64, __ylen=%d\n" , scmc_internal_g_ylen )
;

	}else{
		0;

	 }

	cuda_dm_calc_hamt<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->dphi_dt_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->Y1->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_dm_calc_hamt" )
;
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_dphi_dt_out (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->dphi_dt_out = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_phi_in (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->phi_in = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_A1 (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->A1 = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_Y1 (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Y1 = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_y_cpu_core (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_numvec (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_XLEN (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_YLEN (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_ZLEN (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_ovlp (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_xblock (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_yblock (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_zblock (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_num_ele (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_num_ele_A1 (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_A1 = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_M (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->M = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_Q (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Q = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_DM_A (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DM_A = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_DX (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DX = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_DY (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DY = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_DZ (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DZ = pm);
	return  0 ;
}
int  cuda_dm_calc_hamt_scmc_set_parameter_DT (cuda_dm_calc_hamt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DT = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_init (cuda_pscmc_env *  pe ,cuda_dm_cayley_eqn_J_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_dm_cayley_eqn_J_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_dm_cayley_eqn_J_struct ));
}
int  cuda_dm_cayley_eqn_J_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_dm_cayley_eqn_J_get_num_compute_units (cuda_dm_cayley_eqn_J_struct *  kerstr ){
	return  64 ;
}
int  cuda_dm_cayley_eqn_J_exec (cuda_dm_cayley_eqn_J_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_dm_cayley_eqn_J<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->dphi_dt_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->Y1->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
;

	}else{
			dim3  multiylen = 1 ;

(multiylen.x = 64);
(multiylen.y = 	(  scmc_internal_g_ylen / 64 )
);
	int  rest = 	(  scmc_internal_g_ylen % 64 )
 ;

	if (  	(  rest != 0 )
  ){  
			fprintf ( stderr , "Warning: if __ylen>=65536 then __ylen must be divisible by 64, __ylen=%d\n" , scmc_internal_g_ylen )
;

	}else{
		0;

	 }

	cuda_dm_cayley_eqn_J<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->dphi_dt_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->Y1->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_dm_cayley_eqn_J" )
;
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_dphi_dt_out (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->dphi_dt_out = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_phi_in (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->phi_in = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_A1 (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->A1 = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_Y1 (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Y1 = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_y_cpu_core (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_numvec (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_XLEN (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_YLEN (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_ZLEN (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_ovlp (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_xblock (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_yblock (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_zblock (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_num_ele (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_num_ele_A1 (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_A1 = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_M (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->M = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_Q (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Q = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_DM_A (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DM_A = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_DX (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DX = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_DY (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DY = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_DZ (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DZ = pm);
	return  0 ;
}
int  cuda_dm_cayley_eqn_J_scmc_set_parameter_DT (cuda_dm_cayley_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DT = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_init (cuda_pscmc_env *  pe ,cuda_dm_bihamt_eqn_dydt_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_dm_bihamt_eqn_dydt_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_dm_bihamt_eqn_dydt_struct ));
}
int  cuda_dm_bihamt_eqn_dydt_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_dm_bihamt_eqn_dydt_get_num_compute_units (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ){
	return  64 ;
}
int  cuda_dm_bihamt_eqn_dydt_exec (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_dm_bihamt_eqn_dydt<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->dphi_dt_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->Y1->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
;

	}else{
			dim3  multiylen = 1 ;

(multiylen.x = 64);
(multiylen.y = 	(  scmc_internal_g_ylen / 64 )
);
	int  rest = 	(  scmc_internal_g_ylen % 64 )
 ;

	if (  	(  rest != 0 )
  ){  
			fprintf ( stderr , "Warning: if __ylen>=65536 then __ylen must be divisible by 64, __ylen=%d\n" , scmc_internal_g_ylen )
;

	}else{
		0;

	 }

	cuda_dm_bihamt_eqn_dydt<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->dphi_dt_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->Y1->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_dm_bihamt_eqn_dydt" )
;
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_dphi_dt_out (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->dphi_dt_out = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_phi_in (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->phi_in = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_A1 (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->A1 = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_Y1 (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Y1 = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_y_cpu_core (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_numvec (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_XLEN (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_YLEN (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_ZLEN (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_ovlp (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_xblock (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_yblock (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_zblock (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_num_ele (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_num_ele_A1 (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_A1 = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_M (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->M = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_Q (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Q = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_DM_A (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DM_A = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_DX (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DX = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_DY (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DY = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_DZ (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DZ = pm);
	return  0 ;
}
int  cuda_dm_bihamt_eqn_dydt_scmc_set_parameter_DT (cuda_dm_bihamt_eqn_dydt_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DT = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_init (cuda_pscmc_env *  pe ,cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_dm_bihamt_dual_psi_eqn_J_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_dm_bihamt_dual_psi_eqn_J_struct ));
}
int  cuda_dm_bihamt_dual_psi_eqn_J_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_get_num_compute_units (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ){
	return  64 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_exec (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_dm_bihamt_dual_psi_eqn_J<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->dphi_dt_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->Y1->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
;

	}else{
			dim3  multiylen = 1 ;

(multiylen.x = 64);
(multiylen.y = 	(  scmc_internal_g_ylen / 64 )
);
	int  rest = 	(  scmc_internal_g_ylen % 64 )
 ;

	if (  	(  rest != 0 )
  ){  
			fprintf ( stderr , "Warning: if __ylen>=65536 then __ylen must be divisible by 64, __ylen=%d\n" , scmc_internal_g_ylen )
;

	}else{
		0;

	 }

	cuda_dm_bihamt_dual_psi_eqn_J<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->dphi_dt_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->Y1->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_dm_bihamt_dual_psi_eqn_J" )
;
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_dphi_dt_out (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->dphi_dt_out = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_phi_in (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->phi_in = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_A1 (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->A1 = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_Y1 (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Y1 = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_y_cpu_core (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_numvec (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_XLEN (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_YLEN (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_ZLEN (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_ovlp (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_xblock (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_yblock (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_zblock (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_num_ele (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_num_ele_A1 (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_A1 = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_M (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->M = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_Q (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Q = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_DM_A (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DM_A = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_DX (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DX = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_DY (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DY = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_DZ (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DZ = pm);
	return  0 ;
}
int  cuda_dm_bihamt_dual_psi_eqn_J_scmc_set_parameter_DT (cuda_dm_bihamt_dual_psi_eqn_J_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DT = pm);
	return  0 ;
}
}