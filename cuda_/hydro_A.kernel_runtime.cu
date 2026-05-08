#include <stdio.h>

#include <stdlib.h>

#include "local_header.h"

#include "cuda_pscmc_inc.h"

#include "hydro_A.kernel_inc.h"

#include "hydro_A.kernel.cu"

extern"C"{
int  cuda_hydro_push_vA_init (cuda_pscmc_env *  pe ,cuda_hydro_push_vA_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_hydro_push_vA_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_hydro_push_vA_struct ));
}
int  cuda_hydro_push_vA_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_hydro_push_vA_get_num_compute_units (cuda_hydro_push_vA_struct *  kerstr ){
	return  64 ;
}
int  cuda_hydro_push_vA_exec (cuda_hydro_push_vA_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_hydro_push_vA<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->out_vA->d_data) , ((double * )kerstr->alpha_beta_new->d_data) , ((double * )kerstr->alpha_beta->d_data) , ((double * )kerstr->rho_s_vx->d_data) , ((double * )kerstr->vA->d_data) , ((double * )kerstr->vAzero->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_rho_s_vx->h_data))[0] , (((int * )kerstr->num_ele_vA->h_data))[0] , (((int * )kerstr->num_ele_alpha_beta->h_data))[0] , (((double * )kerstr->QM0->h_data))[0] , (((double * )kerstr->U0->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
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

	cuda_hydro_push_vA<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->out_vA->d_data) , ((double * )kerstr->alpha_beta_new->d_data) , ((double * )kerstr->alpha_beta->d_data) , ((double * )kerstr->rho_s_vx->d_data) , ((double * )kerstr->vA->d_data) , ((double * )kerstr->vAzero->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_rho_s_vx->h_data))[0] , (((int * )kerstr->num_ele_vA->h_data))[0] , (((int * )kerstr->num_ele_alpha_beta->h_data))[0] , (((double * )kerstr->QM0->h_data))[0] , (((double * )kerstr->U0->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_hydro_push_vA" )
;
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_out_vA (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->out_vA = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_alpha_beta_new (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->alpha_beta_new = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_alpha_beta (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->alpha_beta = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_rho_s_vx (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->rho_s_vx = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_vA (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->vA = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_vAzero (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->vAzero = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_y_cpu_core (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_numvec (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_XLEN (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_YLEN (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_ZLEN (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_ovlp (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_xblock (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_yblock (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_zblock (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_num_ele (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_num_ele_rho_s_vx (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_rho_s_vx = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_num_ele_vA (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_vA = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_num_ele_alpha_beta (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_alpha_beta = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_QM0 (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->QM0 = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_U0 (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->U0 = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_DX (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DX = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_DY (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DY = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_DZ (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DZ = pm);
	return  0 ;
}
int  cuda_hydro_push_vA_scmc_set_parameter_DT (cuda_hydro_push_vA_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DT = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_init (cuda_pscmc_env *  pe ,cuda_hydro_push_jac_alpha_beta_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_hydro_push_jac_alpha_beta_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_hydro_push_jac_alpha_beta_struct ));
}
int  cuda_hydro_push_jac_alpha_beta_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_hydro_push_jac_alpha_beta_get_num_compute_units (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ){
	return  64 ;
}
int  cuda_hydro_push_jac_alpha_beta_exec (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_hydro_push_jac_alpha_beta<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->out_alpha_beta->d_data) , ((double * )kerstr->alpha_beta_new->d_data) , ((double * )kerstr->alpha_beta->d_data) , ((double * )kerstr->rho_s_vx->d_data) , ((double * )kerstr->vA->d_data) , ((double * )kerstr->vAzero->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_rho_s_vx->h_data))[0] , (((int * )kerstr->num_ele_vA->h_data))[0] , (((int * )kerstr->num_ele_alpha_beta->h_data))[0] , (((double * )kerstr->QM0->h_data))[0] , (((double * )kerstr->U0->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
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

	cuda_hydro_push_jac_alpha_beta<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->out_alpha_beta->d_data) , ((double * )kerstr->alpha_beta_new->d_data) , ((double * )kerstr->alpha_beta->d_data) , ((double * )kerstr->rho_s_vx->d_data) , ((double * )kerstr->vA->d_data) , ((double * )kerstr->vAzero->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_rho_s_vx->h_data))[0] , (((int * )kerstr->num_ele_vA->h_data))[0] , (((int * )kerstr->num_ele_alpha_beta->h_data))[0] , (((double * )kerstr->QM0->h_data))[0] , (((double * )kerstr->U0->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_hydro_push_jac_alpha_beta" )
;
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_out_alpha_beta (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->out_alpha_beta = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_alpha_beta_new (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->alpha_beta_new = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_alpha_beta (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->alpha_beta = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_rho_s_vx (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->rho_s_vx = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_vA (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->vA = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_vAzero (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->vAzero = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_y_cpu_core (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_numvec (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_XLEN (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_YLEN (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_ZLEN (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_ovlp (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_xblock (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_yblock (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_zblock (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_num_ele (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_num_ele_rho_s_vx (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_rho_s_vx = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_num_ele_vA (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_vA = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_num_ele_alpha_beta (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_alpha_beta = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_QM0 (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->QM0 = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_U0 (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->U0 = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_DX (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DX = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_DY (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DY = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_DZ (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DZ = pm);
	return  0 ;
}
int  cuda_hydro_push_jac_alpha_beta_scmc_set_parameter_DT (cuda_hydro_push_jac_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DT = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_init (cuda_pscmc_env *  pe ,cuda_hydro_push_alpha_beta_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_hydro_push_alpha_beta_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_hydro_push_alpha_beta_struct ));
}
int  cuda_hydro_push_alpha_beta_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_hydro_push_alpha_beta_get_num_compute_units (cuda_hydro_push_alpha_beta_struct *  kerstr ){
	return  64 ;
}
int  cuda_hydro_push_alpha_beta_exec (cuda_hydro_push_alpha_beta_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_hydro_push_alpha_beta<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->out_alpha_beta->d_data) , ((double * )kerstr->alpha_beta_new->d_data) , ((double * )kerstr->alpha_beta->d_data) , ((double * )kerstr->rho_s_vx->d_data) , ((double * )kerstr->vA->d_data) , ((double * )kerstr->vAzero->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_rho_s_vx->h_data))[0] , (((int * )kerstr->num_ele_vA->h_data))[0] , (((int * )kerstr->num_ele_alpha_beta->h_data))[0] , (((double * )kerstr->QM0->h_data))[0] , (((double * )kerstr->U0->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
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

	cuda_hydro_push_alpha_beta<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->out_alpha_beta->d_data) , ((double * )kerstr->alpha_beta_new->d_data) , ((double * )kerstr->alpha_beta->d_data) , ((double * )kerstr->rho_s_vx->d_data) , ((double * )kerstr->vA->d_data) , ((double * )kerstr->vAzero->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_rho_s_vx->h_data))[0] , (((int * )kerstr->num_ele_vA->h_data))[0] , (((int * )kerstr->num_ele_alpha_beta->h_data))[0] , (((double * )kerstr->QM0->h_data))[0] , (((double * )kerstr->U0->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_hydro_push_alpha_beta" )
;
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_out_alpha_beta (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->out_alpha_beta = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_alpha_beta_new (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->alpha_beta_new = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_alpha_beta (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->alpha_beta = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_rho_s_vx (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->rho_s_vx = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_vA (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->vA = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_vAzero (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->vAzero = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_y_cpu_core (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_numvec (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_XLEN (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_YLEN (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_ZLEN (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_ovlp (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_xblock (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_yblock (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_zblock (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_num_ele (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_num_ele_rho_s_vx (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_rho_s_vx = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_num_ele_vA (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_vA = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_num_ele_alpha_beta (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_alpha_beta = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_QM0 (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->QM0 = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_U0 (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->U0 = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_DX (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DX = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_DY (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DY = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_DZ (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DZ = pm);
	return  0 ;
}
int  cuda_hydro_push_alpha_beta_scmc_set_parameter_DT (cuda_hydro_push_alpha_beta_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DT = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_init (cuda_pscmc_env *  pe ,cuda_hydro_push_vx_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_hydro_push_vx_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_hydro_push_vx_struct ));
}
int  cuda_hydro_push_vx_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_hydro_push_vx_get_num_compute_units (cuda_hydro_push_vx_struct *  kerstr ){
	return  64 ;
}
int  cuda_hydro_push_vx_exec (cuda_hydro_push_vx_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_hydro_push_vx<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->out_rho_s_vx->d_data) , ((double * )kerstr->alpha_beta_new->d_data) , ((double * )kerstr->alpha_beta->d_data) , ((double * )kerstr->rho_s_vx->d_data) , ((double * )kerstr->vA->d_data) , ((double * )kerstr->vAzero->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_rho_s_vx->h_data))[0] , (((int * )kerstr->num_ele_vA->h_data))[0] , (((int * )kerstr->num_ele_alpha_beta->h_data))[0] , (((double * )kerstr->QM0->h_data))[0] , (((double * )kerstr->U0->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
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

	cuda_hydro_push_vx<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->out_rho_s_vx->d_data) , ((double * )kerstr->alpha_beta_new->d_data) , ((double * )kerstr->alpha_beta->d_data) , ((double * )kerstr->rho_s_vx->d_data) , ((double * )kerstr->vA->d_data) , ((double * )kerstr->vAzero->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_rho_s_vx->h_data))[0] , (((int * )kerstr->num_ele_vA->h_data))[0] , (((int * )kerstr->num_ele_alpha_beta->h_data))[0] , (((double * )kerstr->QM0->h_data))[0] , (((double * )kerstr->U0->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_hydro_push_vx" )
;
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_out_rho_s_vx (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->out_rho_s_vx = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_alpha_beta_new (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->alpha_beta_new = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_alpha_beta (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->alpha_beta = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_rho_s_vx (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->rho_s_vx = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_vA (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->vA = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_vAzero (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->vAzero = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_y_cpu_core (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_numvec (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_XLEN (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_YLEN (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_ZLEN (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_ovlp (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_xblock (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_yblock (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_zblock (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_num_ele (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_num_ele_rho_s_vx (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_rho_s_vx = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_num_ele_vA (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_vA = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_num_ele_alpha_beta (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_alpha_beta = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_QM0 (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->QM0 = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_U0 (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->U0 = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_DX (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DX = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_DY (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DY = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_DZ (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DZ = pm);
	return  0 ;
}
int  cuda_hydro_push_vx_scmc_set_parameter_DT (cuda_hydro_push_vx_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DT = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_init (cuda_pscmc_env *  pe ,cuda_hydro_push_rho_s_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_hydro_push_rho_s_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_hydro_push_rho_s_struct ));
}
int  cuda_hydro_push_rho_s_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_hydro_push_rho_s_get_num_compute_units (cuda_hydro_push_rho_s_struct *  kerstr ){
	return  64 ;
}
int  cuda_hydro_push_rho_s_exec (cuda_hydro_push_rho_s_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_hydro_push_rho_s<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->out_rho_s_vx->d_data) , ((double * )kerstr->alpha_beta_new->d_data) , ((double * )kerstr->alpha_beta->d_data) , ((double * )kerstr->rho_s_vx->d_data) , ((double * )kerstr->vA->d_data) , ((double * )kerstr->vAzero->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_rho_s_vx->h_data))[0] , (((int * )kerstr->num_ele_vA->h_data))[0] , (((int * )kerstr->num_ele_alpha_beta->h_data))[0] , (((double * )kerstr->QM0->h_data))[0] , (((double * )kerstr->U0->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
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

	cuda_hydro_push_rho_s<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->out_rho_s_vx->d_data) , ((double * )kerstr->alpha_beta_new->d_data) , ((double * )kerstr->alpha_beta->d_data) , ((double * )kerstr->rho_s_vx->d_data) , ((double * )kerstr->vA->d_data) , ((double * )kerstr->vAzero->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_rho_s_vx->h_data))[0] , (((int * )kerstr->num_ele_vA->h_data))[0] , (((int * )kerstr->num_ele_alpha_beta->h_data))[0] , (((double * )kerstr->QM0->h_data))[0] , (((double * )kerstr->U0->h_data))[0] , (((double * )kerstr->DX->h_data))[0] , (((double * )kerstr->DY->h_data))[0] , (((double * )kerstr->DZ->h_data))[0] , (((double * )kerstr->DT->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_hydro_push_rho_s" )
;
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_out_rho_s_vx (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->out_rho_s_vx = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_alpha_beta_new (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->alpha_beta_new = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_alpha_beta (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->alpha_beta = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_rho_s_vx (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->rho_s_vx = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_vA (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->vA = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_vAzero (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->vAzero = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_y_cpu_core (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_numvec (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_XLEN (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_YLEN (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_ZLEN (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_ovlp (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_xblock (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_yblock (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_zblock (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_num_ele (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_num_ele_rho_s_vx (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_rho_s_vx = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_num_ele_vA (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_vA = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_num_ele_alpha_beta (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_alpha_beta = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_QM0 (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->QM0 = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_U0 (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->U0 = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_DX (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DX = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_DY (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DY = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_DZ (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DZ = pm);
	return  0 ;
}
int  cuda_hydro_push_rho_s_scmc_set_parameter_DT (cuda_hydro_push_rho_s_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DT = pm);
	return  0 ;
}
}