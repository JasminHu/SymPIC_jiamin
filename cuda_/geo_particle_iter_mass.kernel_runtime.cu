#include <stdio.h>

#include <stdlib.h>

#include "local_header.h"

#include "cuda_pscmc_inc.h"

#include "geo_particle_iter_mass.kernel_inc.h"

#include "geo_particle_iter_mass.kernel.cu"

extern"C"{
int  cuda_relng_1st_sg2_small_grids_init (cuda_pscmc_env *  pe ,cuda_relng_1st_sg2_small_grids_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_relng_1st_sg2_small_grids_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_relng_1st_sg2_small_grids_struct ));
}
int  cuda_relng_1st_sg2_small_grids_get_xlen (){
	return  4 ;
}
int  cuda_relng_1st_sg2_small_grids_get_num_compute_units (cuda_relng_1st_sg2_small_grids_struct *  kerstr ){
	return  64 ;
}
int  cuda_relng_1st_sg2_small_grids_exec (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_relng_1st_sg2_small_grids<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->LFoutJ->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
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

	cuda_relng_1st_sg2_small_grids<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->LFoutJ->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_relng_1st_sg2_small_grids" )
;
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_inoutput (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inoutput = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_xyzw (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_cu_cache (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_cu_xyzw (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_xoffset (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xoffset = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_yoffset (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yoffset = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_zoffset (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zoffset = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_fieldE (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_fieldB (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_fieldB1 (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB1 = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_LFoutJ (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->LFoutJ = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_XLEN (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_YLEN (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_ZLEN (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_ovlp (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_numvec (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_num_ele (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_grid_cache_len (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_cu_cache_length (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_DELTA_X (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_DELTA_Y (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_DELTA_Z (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_Mass0 (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_Charge0 (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_Deltat (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_Tori_X0 (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Tori_X0 = pm);
	return  0 ;
}
int  cuda_relng_1st_sg2_small_grids_scmc_set_parameter_Solve_Err (cuda_relng_1st_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Solve_Err = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_init (cuda_pscmc_env *  pe ,cuda_relng_1st_small_grids_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_relng_1st_small_grids_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_relng_1st_small_grids_struct ));
}
int  cuda_relng_1st_small_grids_get_xlen (){
	return  4 ;
}
int  cuda_relng_1st_small_grids_get_num_compute_units (cuda_relng_1st_small_grids_struct *  kerstr ){
	return  64 ;
}
int  cuda_relng_1st_small_grids_exec (cuda_relng_1st_small_grids_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_relng_1st_small_grids<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->LFoutJ->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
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

	cuda_relng_1st_small_grids<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->LFoutJ->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_relng_1st_small_grids" )
;
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_inoutput (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inoutput = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_xyzw (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_cu_cache (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_cu_xyzw (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_xoffset (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xoffset = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_yoffset (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yoffset = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_zoffset (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zoffset = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_fieldE (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_fieldB (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_fieldB1 (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB1 = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_LFoutJ (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->LFoutJ = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_XLEN (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_YLEN (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_ZLEN (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_ovlp (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_numvec (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_num_ele (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_grid_cache_len (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_cu_cache_length (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_DELTA_X (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_DELTA_Y (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_DELTA_Z (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_Mass0 (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_Charge0 (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_Deltat (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_Tori_X0 (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Tori_X0 = pm);
	return  0 ;
}
int  cuda_relng_1st_small_grids_scmc_set_parameter_Solve_Err (cuda_relng_1st_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Solve_Err = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_init (cuda_pscmc_env *  pe ,cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_geo_rel_1st_bwd_sg2_small_grids_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_geo_rel_1st_bwd_sg2_small_grids_struct ));
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_get_xlen (){
	return  4 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_get_num_compute_units (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ){
	return  64 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_exec (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_geo_rel_1st_bwd_sg2_small_grids<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->LFoutJ->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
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

	cuda_geo_rel_1st_bwd_sg2_small_grids<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->LFoutJ->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_geo_rel_1st_bwd_sg2_small_grids" )
;
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_inoutput (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inoutput = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_xyzw (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_cu_cache (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_cu_xyzw (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_xoffset (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xoffset = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_yoffset (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yoffset = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_zoffset (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zoffset = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_fieldE (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_fieldB (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_fieldB1 (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB1 = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_LFoutJ (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->LFoutJ = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_XLEN (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_YLEN (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_ZLEN (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_ovlp (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_numvec (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_num_ele (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_grid_cache_len (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_cu_cache_length (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_DELTA_X (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_DELTA_Y (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_DELTA_Z (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_Mass0 (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_Charge0 (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_Deltat (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_Tori_X0 (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Tori_X0 = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_sg2_small_grids_scmc_set_parameter_Solve_Err (cuda_geo_rel_1st_bwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Solve_Err = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_init (cuda_pscmc_env *  pe ,cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_geo_rel_1st_bwd_small_grids_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_geo_rel_1st_bwd_small_grids_struct ));
}
int  cuda_geo_rel_1st_bwd_small_grids_get_xlen (){
	return  4 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_get_num_compute_units (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ){
	return  64 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_exec (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_geo_rel_1st_bwd_small_grids<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->LFoutJ->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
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

	cuda_geo_rel_1st_bwd_small_grids<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->LFoutJ->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_geo_rel_1st_bwd_small_grids" )
;
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_inoutput (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inoutput = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_xyzw (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_cu_cache (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_cu_xyzw (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_xoffset (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xoffset = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_yoffset (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yoffset = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_zoffset (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zoffset = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_fieldE (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_fieldB (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_fieldB1 (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB1 = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_LFoutJ (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->LFoutJ = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_XLEN (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_YLEN (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_ZLEN (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_ovlp (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_numvec (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_num_ele (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_grid_cache_len (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_cu_cache_length (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_DELTA_X (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_DELTA_Y (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_DELTA_Z (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_Mass0 (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_Charge0 (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_Deltat (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_Tori_X0 (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Tori_X0 = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_bwd_small_grids_scmc_set_parameter_Solve_Err (cuda_geo_rel_1st_bwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Solve_Err = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_init (cuda_pscmc_env *  pe ,cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_geo_rel_1st_fwd_sg2_small_grids_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_geo_rel_1st_fwd_sg2_small_grids_struct ));
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_get_xlen (){
	return  4 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_get_num_compute_units (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ){
	return  64 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_exec (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_geo_rel_1st_fwd_sg2_small_grids<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->LFoutJ->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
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

	cuda_geo_rel_1st_fwd_sg2_small_grids<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->LFoutJ->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_geo_rel_1st_fwd_sg2_small_grids" )
;
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_inoutput (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inoutput = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_xyzw (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_cu_cache (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_cu_xyzw (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_xoffset (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xoffset = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_yoffset (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yoffset = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_zoffset (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zoffset = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_fieldE (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_fieldB (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_fieldB1 (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB1 = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_LFoutJ (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->LFoutJ = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_XLEN (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_YLEN (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_ZLEN (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_ovlp (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_numvec (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_num_ele (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_grid_cache_len (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_cu_cache_length (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_DELTA_X (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_DELTA_Y (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_DELTA_Z (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_Mass0 (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_Charge0 (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_Deltat (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_Tori_X0 (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Tori_X0 = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_sg2_small_grids_scmc_set_parameter_Solve_Err (cuda_geo_rel_1st_fwd_sg2_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Solve_Err = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_init (cuda_pscmc_env *  pe ,cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_geo_rel_1st_fwd_small_grids_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_geo_rel_1st_fwd_small_grids_struct ));
}
int  cuda_geo_rel_1st_fwd_small_grids_get_xlen (){
	return  4 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_get_num_compute_units (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ){
	return  64 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_exec (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_geo_rel_1st_fwd_small_grids<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->LFoutJ->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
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

	cuda_geo_rel_1st_fwd_small_grids<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->LFoutJ->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_geo_rel_1st_fwd_small_grids" )
;
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_inoutput (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inoutput = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_xyzw (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_cu_cache (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_cu_xyzw (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_xoffset (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xoffset = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_yoffset (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yoffset = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_zoffset (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zoffset = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_fieldE (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_fieldB (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_fieldB1 (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB1 = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_LFoutJ (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->LFoutJ = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_XLEN (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_YLEN (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_ZLEN (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_ovlp (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_numvec (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_num_ele (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_grid_cache_len (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_cu_cache_length (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_DELTA_X (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_DELTA_Y (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_DELTA_Z (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_Mass0 (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_Charge0 (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_Deltat (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_Tori_X0 (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Tori_X0 = pm);
	return  0 ;
}
int  cuda_geo_rel_1st_fwd_small_grids_scmc_set_parameter_Solve_Err (cuda_geo_rel_1st_fwd_small_grids_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Solve_Err = pm);
	return  0 ;
}
}