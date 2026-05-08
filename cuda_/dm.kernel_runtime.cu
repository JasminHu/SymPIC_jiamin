#include <stdio.h>

#include <stdlib.h>

#include "local_header.h"

#include "cuda_pscmc_inc.h"

#include "dm.kernel_inc.h"

#include "dm.kernel.cu"

extern"C"{
int  cuda_dm_1st_eqn_right_init (cuda_pscmc_env *  pe ,cuda_dm_1st_eqn_right_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_dm_1st_eqn_right_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_dm_1st_eqn_right_struct ));
}
int  cuda_dm_1st_eqn_right_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_dm_1st_eqn_right_get_num_compute_units (cuda_dm_1st_eqn_right_struct *  kerstr ){
	return  64 ;
}
int  cuda_dm_1st_eqn_right_exec (cuda_dm_1st_eqn_right_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_dm_1st_eqn_right<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->phi_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->phi_1->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->A2->d_data) , ((double * )kerstr->A3->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->DT->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] )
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

	cuda_dm_1st_eqn_right<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->phi_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->phi_1->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->A2->d_data) , ((double * )kerstr->A3->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->DT->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_dm_1st_eqn_right" )
;
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_phi_out (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->phi_out = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_phi_in (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->phi_in = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_phi_1 (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->phi_1 = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_A1 (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->A1 = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_A2 (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->A2 = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_A3 (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->A3 = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_y_cpu_core (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_numvec (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_XLEN (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_YLEN (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_ZLEN (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_ovlp (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_xblock (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_yblock (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_zblock (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_num_ele (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_num_ele_A1 (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_A1 = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_DT (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DT = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_M (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->M = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_Q (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Q = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_right_scmc_set_parameter_DM_A (cuda_dm_1st_eqn_right_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DM_A = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_init (cuda_pscmc_env *  pe ,cuda_dm_1st_eqn_core_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_dm_1st_eqn_core_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_dm_1st_eqn_core_struct ));
}
int  cuda_dm_1st_eqn_core_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_dm_1st_eqn_core_get_num_compute_units (cuda_dm_1st_eqn_core_struct *  kerstr ){
	return  64 ;
}
int  cuda_dm_1st_eqn_core_exec (cuda_dm_1st_eqn_core_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_dm_1st_eqn_core<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->phi_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->phi_1->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->A2->d_data) , ((double * )kerstr->A3->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->DT->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] )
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

	cuda_dm_1st_eqn_core<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->phi_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->phi_1->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->A2->d_data) , ((double * )kerstr->A3->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->DT->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_dm_1st_eqn_core" )
;
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_phi_out (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->phi_out = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_phi_in (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->phi_in = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_phi_1 (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->phi_1 = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_A1 (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->A1 = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_A2 (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->A2 = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_A3 (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->A3 = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_y_cpu_core (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_numvec (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_XLEN (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_YLEN (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_ZLEN (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_ovlp (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_xblock (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_yblock (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_zblock (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_num_ele (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_num_ele_A1 (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_A1 = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_DT (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DT = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_M (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->M = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_Q (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Q = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_core_scmc_set_parameter_DM_A (cuda_dm_1st_eqn_core_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DM_A = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_init (cuda_pscmc_env *  pe ,cuda_dm_1st_eqn_fdtd_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_dm_1st_eqn_fdtd_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_dm_1st_eqn_fdtd_struct ));
}
int  cuda_dm_1st_eqn_fdtd_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_dm_1st_eqn_fdtd_get_num_compute_units (cuda_dm_1st_eqn_fdtd_struct *  kerstr ){
	return  64 ;
}
int  cuda_dm_1st_eqn_fdtd_exec (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_dm_1st_eqn_fdtd<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->phi_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->phi_1->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->A2->d_data) , ((double * )kerstr->A3->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->DT->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] )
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

	cuda_dm_1st_eqn_fdtd<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->phi_out->d_data) , ((double * )kerstr->phi_in->d_data) , ((double * )kerstr->phi_1->d_data) , ((double * )kerstr->A1->d_data) , ((double * )kerstr->A2->d_data) , ((double * )kerstr->A3->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((int * )kerstr->num_ele_A1->h_data))[0] , (((double * )kerstr->DT->h_data))[0] , (((double * )kerstr->M->h_data))[0] , (((double * )kerstr->Q->h_data))[0] , (((double * )kerstr->DM_A->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_dm_1st_eqn_fdtd" )
;
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_phi_out (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->phi_out = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_phi_in (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->phi_in = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_phi_1 (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->phi_1 = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_A1 (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->A1 = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_A2 (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->A2 = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_A3 (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->A3 = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_y_cpu_core (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_numvec (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_XLEN (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_YLEN (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_ZLEN (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_ovlp (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_xblock (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_yblock (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_zblock (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_num_ele (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_num_ele_A1 (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele_A1 = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_DT (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DT = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_M (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->M = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_Q (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Q = pm);
	return  0 ;
}
int  cuda_dm_1st_eqn_fdtd_scmc_set_parameter_DM_A (cuda_dm_1st_eqn_fdtd_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DM_A = pm);
	return  0 ;
}
}