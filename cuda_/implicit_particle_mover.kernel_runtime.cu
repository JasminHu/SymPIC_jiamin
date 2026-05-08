#include <stdio.h>

#include <stdlib.h>

#include "local_header.h"

#include "cuda_pscmc_inc.h"

#include "implicit_particle_mover.kernel_inc.h"

#include "implicit_particle_mover.kernel.cu"

extern"C"{
int  cuda_split_pass_xyzE_particle_push_r_init (cuda_pscmc_env *  pe ,cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_split_pass_xyzE_particle_push_r_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_split_pass_xyzE_particle_push_r_struct ));
}
int  cuda_split_pass_xyzE_particle_push_r_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_split_pass_xyzE_particle_push_r_get_num_compute_units (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ){
	return  64 ;
}
int  cuda_split_pass_xyzE_particle_push_r_exec (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_split_pass_xyzE_particle_push_r<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->FoutJ->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((int * )kerstr->N_l->h_data))[0] , (((int * )kerstr->N_M->h_data))[0] , (((int * )kerstr->push_J->h_data))[0] )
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

	cuda_split_pass_xyzE_particle_push_r<<<multiylen,scmc_internal_g_xlen>>> ( ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->FoutJ->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((int * )kerstr->N_l->h_data))[0] , (((int * )kerstr->N_M->h_data))[0] , (((int * )kerstr->push_J->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_split_pass_xyzE_particle_push_r" )
;
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_xyzw (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_cu_cache (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_cu_xyzw (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_fieldE (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_fieldB (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_FoutJ (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJ = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_XLEN (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_YLEN (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_ZLEN (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_ovlp (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_numvec (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_num_ele (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_grid_cache_len (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_cu_cache_length (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_Mass0 (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_Charge0 (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_Deltat (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_DELTA_X (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_DELTA_Y (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_DELTA_Z (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_N_l (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->N_l = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_N_M (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->N_M = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_push_r_scmc_set_parameter_push_J (cuda_split_pass_xyzE_particle_push_r_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->push_J = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_init (cuda_pscmc_env *  pe ,cuda_split_pass_xyzE_particle_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_split_pass_xyzE_particle_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_split_pass_xyzE_particle_struct ));
}
int  cuda_split_pass_xyzE_particle_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_split_pass_xyzE_particle_get_num_compute_units (cuda_split_pass_xyzE_particle_struct *  kerstr ){
	return  64 ;
}
int  cuda_split_pass_xyzE_particle_exec (cuda_split_pass_xyzE_particle_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_split_pass_xyzE_particle<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->FoutJ->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((int * )kerstr->N_l->h_data))[0] , (((int * )kerstr->N_M->h_data))[0] , (((int * )kerstr->push_J->h_data))[0] )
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

	cuda_split_pass_xyzE_particle<<<multiylen,scmc_internal_g_xlen>>> ( ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->FoutJ->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((int * )kerstr->N_l->h_data))[0] , (((int * )kerstr->N_M->h_data))[0] , (((int * )kerstr->push_J->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_split_pass_xyzE_particle" )
;
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_xyzw (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_cu_cache (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_cu_xyzw (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_fieldE (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_fieldB (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_FoutJ (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJ = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_XLEN (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_YLEN (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_ZLEN (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_ovlp (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_numvec (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_num_ele (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_grid_cache_len (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_cu_cache_length (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_Mass0 (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_Charge0 (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_Deltat (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_DELTA_X (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_DELTA_Y (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_DELTA_Z (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_N_l (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->N_l = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_N_M (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->N_M = pm);
	return  0 ;
}
int  cuda_split_pass_xyzE_particle_scmc_set_parameter_push_J (cuda_split_pass_xyzE_particle_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->push_J = pm);
	return  0 ;
}
}