#include <stdio.h>

#include <stdlib.h>

#include "local_header.h"

#include "cuda_pscmc_inc.h"

#include "geoslab_relng_2nd_cpp_particle_iter.kernel_inc.h"

#include "geoslab_relng_2nd_cpp_particle_iter.kernel.cu"

extern"C"{
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_init (cuda_pscmc_env *  pe ,cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct ));
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_get_xlen (){
	return  4 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_get_num_compute_units (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ){
	return  64 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_exec (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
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

	cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_cpp_implicit_2nd_slab_nr_midp_nopushJ" )
;
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_inoutput (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inoutput = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_xyzw (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_cu_cache (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_cu_xyzw (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_xoffset (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_yoffset (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_zoffset (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_fieldE (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_fieldB (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_fieldB1 (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_fielddB1 (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fielddB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_FoutJ (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJ = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_FoutJloop (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJloop = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_XLEN (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_YLEN (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_ZLEN (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_ovlp (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_numvec (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_num_ele (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_grid_cache_len (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_cu_cache_length (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_DELTA_X (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_DELTA_Y (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_DELTA_Z (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_Mass0 (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_Charge0 (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_Deltat (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_Tori_X0 (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Tori_X0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_scmc_set_parameter_Solve_Err (cuda_cpp_implicit_2nd_slab_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Solve_Err = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_init (cuda_pscmc_env *  pe ,cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct ));
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_get_xlen (){
	return  4 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_get_num_compute_units (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ){
	return  64 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_exec (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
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

	cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_cpp_implicit_2nd_slab_nr_midp_nopush_par" )
;
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_inoutput (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inoutput = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_xyzw (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_cu_cache (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_cu_xyzw (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_xoffset (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_yoffset (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_zoffset (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_fieldE (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_fieldB (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_fieldB1 (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_fielddB1 (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fielddB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_FoutJ (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJ = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_FoutJloop (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJloop = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_XLEN (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_YLEN (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_ZLEN (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_ovlp (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_numvec (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_num_ele (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_grid_cache_len (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_cu_cache_length (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_DELTA_X (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_DELTA_Y (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_DELTA_Z (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_Mass0 (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_Charge0 (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_Deltat (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_Tori_X0 (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Tori_X0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_scmc_set_parameter_Solve_Err (cuda_cpp_implicit_2nd_slab_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Solve_Err = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_init (cuda_pscmc_env *  pe ,cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_cpp_implicit_2nd_slab_nr_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_cpp_implicit_2nd_slab_nr_struct ));
}
int  cuda_cpp_implicit_2nd_slab_nr_get_xlen (){
	return  4 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_get_num_compute_units (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ){
	return  64 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_exec (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_cpp_implicit_2nd_slab_nr<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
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

	cuda_cpp_implicit_2nd_slab_nr<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_cpp_implicit_2nd_slab_nr" )
;
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_inoutput (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inoutput = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_xyzw (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_cu_cache (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_cu_xyzw (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_xoffset (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_yoffset (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_zoffset (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_fieldE (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_fieldB (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_fieldB1 (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_fielddB1 (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fielddB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_FoutJ (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJ = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_FoutJloop (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJloop = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_XLEN (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_YLEN (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_ZLEN (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_ovlp (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_numvec (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_num_ele (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_grid_cache_len (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_cu_cache_length (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_DELTA_X (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_DELTA_Y (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_DELTA_Z (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_Mass0 (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_Charge0 (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_Deltat (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_Tori_X0 (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Tori_X0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_nr_scmc_set_parameter_Solve_Err (cuda_cpp_implicit_2nd_slab_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Solve_Err = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_init (cuda_pscmc_env *  pe ,cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct ));
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_get_xlen (){
	return  4 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_get_num_compute_units (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ){
	return  64 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_exec (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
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

	cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_cpp_implicit_2nd_slab_rel_midp_nopushJ" )
;
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_inoutput (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inoutput = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_xyzw (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_cu_cache (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_cu_xyzw (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_xoffset (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_yoffset (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_zoffset (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_fieldE (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_fieldB (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_fieldB1 (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_fielddB1 (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fielddB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_FoutJ (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJ = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_FoutJloop (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJloop = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_XLEN (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_YLEN (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_ZLEN (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_ovlp (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_numvec (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_num_ele (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_grid_cache_len (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_cu_cache_length (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_DELTA_X (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_DELTA_Y (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_DELTA_Z (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_Mass0 (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_Charge0 (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_Deltat (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_Tori_X0 (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Tori_X0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_scmc_set_parameter_Solve_Err (cuda_cpp_implicit_2nd_slab_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Solve_Err = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_init (cuda_pscmc_env *  pe ,cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct ));
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_get_xlen (){
	return  4 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_get_num_compute_units (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ){
	return  64 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_exec (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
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

	cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_cpp_implicit_2nd_slab_rel_midp_nopush_par" )
;
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_inoutput (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inoutput = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_xyzw (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_cu_cache (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_cu_xyzw (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_xoffset (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_yoffset (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_zoffset (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_fieldE (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_fieldB (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_fieldB1 (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_fielddB1 (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fielddB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_FoutJ (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJ = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_FoutJloop (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJloop = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_XLEN (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_YLEN (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_ZLEN (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_ovlp (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_numvec (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_num_ele (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_grid_cache_len (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_cu_cache_length (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_DELTA_X (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_DELTA_Y (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_DELTA_Z (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_Mass0 (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_Charge0 (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_Deltat (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_Tori_X0 (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Tori_X0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_scmc_set_parameter_Solve_Err (cuda_cpp_implicit_2nd_slab_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Solve_Err = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_init (cuda_pscmc_env *  pe ,cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_cpp_implicit_2nd_slab_rel_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_cpp_implicit_2nd_slab_rel_struct ));
}
int  cuda_cpp_implicit_2nd_slab_rel_get_xlen (){
	return  4 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_get_num_compute_units (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ){
	return  64 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_exec (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_cpp_implicit_2nd_slab_rel<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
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

	cuda_cpp_implicit_2nd_slab_rel<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_cpp_implicit_2nd_slab_rel" )
;
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_inoutput (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inoutput = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_xyzw (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_cu_cache (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_cu_xyzw (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_xoffset (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_yoffset (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_zoffset (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_fieldE (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_fieldB (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_fieldB1 (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_fielddB1 (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fielddB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_FoutJ (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJ = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_FoutJloop (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJloop = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_XLEN (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_YLEN (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_ZLEN (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_ovlp (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_numvec (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_num_ele (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_grid_cache_len (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_cu_cache_length (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_DELTA_X (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_DELTA_Y (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_DELTA_Z (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_Mass0 (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_Charge0 (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_Deltat (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_Tori_X0 (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Tori_X0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_slab_rel_scmc_set_parameter_Solve_Err (cuda_cpp_implicit_2nd_slab_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Solve_Err = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_init (cuda_pscmc_env *  pe ,cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct ));
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_get_xlen (){
	return  4 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_get_num_compute_units (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ){
	return  64 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_exec (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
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

	cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_cpp_implicit_2nd_tori_nr_midp_nopushJ" )
;
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_inoutput (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inoutput = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_xyzw (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_cu_cache (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_cu_xyzw (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_xoffset (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_yoffset (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_zoffset (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_fieldE (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_fieldB (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_fieldB1 (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_fielddB1 (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fielddB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_FoutJ (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJ = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_FoutJloop (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJloop = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_XLEN (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_YLEN (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_ZLEN (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_ovlp (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_numvec (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_num_ele (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_grid_cache_len (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_cu_cache_length (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_DELTA_X (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_DELTA_Y (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_DELTA_Z (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_Mass0 (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_Charge0 (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_Deltat (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_Tori_X0 (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Tori_X0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_scmc_set_parameter_Solve_Err (cuda_cpp_implicit_2nd_tori_nr_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Solve_Err = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_init (cuda_pscmc_env *  pe ,cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct ));
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_get_xlen (){
	return  4 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_get_num_compute_units (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ){
	return  64 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_exec (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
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

	cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_cpp_implicit_2nd_tori_nr_midp_nopush_par" )
;
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_inoutput (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inoutput = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_xyzw (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_cu_cache (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_cu_xyzw (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_xoffset (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_yoffset (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_zoffset (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_fieldE (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_fieldB (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_fieldB1 (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_fielddB1 (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fielddB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_FoutJ (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJ = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_FoutJloop (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJloop = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_XLEN (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_YLEN (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_ZLEN (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_ovlp (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_numvec (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_num_ele (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_grid_cache_len (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_cu_cache_length (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_DELTA_X (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_DELTA_Y (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_DELTA_Z (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_Mass0 (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_Charge0 (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_Deltat (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_Tori_X0 (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Tori_X0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_scmc_set_parameter_Solve_Err (cuda_cpp_implicit_2nd_tori_nr_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Solve_Err = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_init (cuda_pscmc_env *  pe ,cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_cpp_implicit_2nd_tori_nr_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_cpp_implicit_2nd_tori_nr_struct ));
}
int  cuda_cpp_implicit_2nd_tori_nr_get_xlen (){
	return  4 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_get_num_compute_units (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ){
	return  64 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_exec (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_cpp_implicit_2nd_tori_nr<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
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

	cuda_cpp_implicit_2nd_tori_nr<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_cpp_implicit_2nd_tori_nr" )
;
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_inoutput (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inoutput = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_xyzw (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_cu_cache (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_cu_xyzw (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_xoffset (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_yoffset (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_zoffset (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_fieldE (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_fieldB (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_fieldB1 (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_fielddB1 (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fielddB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_FoutJ (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJ = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_FoutJloop (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJloop = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_XLEN (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_YLEN (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_ZLEN (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_ovlp (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_numvec (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_num_ele (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_grid_cache_len (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_cu_cache_length (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_DELTA_X (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_DELTA_Y (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_DELTA_Z (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_Mass0 (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_Charge0 (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_Deltat (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_Tori_X0 (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Tori_X0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_nr_scmc_set_parameter_Solve_Err (cuda_cpp_implicit_2nd_tori_nr_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Solve_Err = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_init (cuda_pscmc_env *  pe ,cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct ));
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_get_xlen (){
	return  4 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_get_num_compute_units (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ){
	return  64 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_exec (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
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

	cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_cpp_implicit_2nd_tori_rel_midp_nopushJ" )
;
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_inoutput (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inoutput = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_xyzw (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_cu_cache (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_cu_xyzw (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_xoffset (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_yoffset (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_zoffset (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_fieldE (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_fieldB (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_fieldB1 (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_fielddB1 (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fielddB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_FoutJ (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJ = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_FoutJloop (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJloop = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_XLEN (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_YLEN (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_ZLEN (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_ovlp (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_numvec (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_num_ele (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_grid_cache_len (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_cu_cache_length (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_DELTA_X (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_DELTA_Y (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_DELTA_Z (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_Mass0 (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_Charge0 (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_Deltat (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_Tori_X0 (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Tori_X0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_scmc_set_parameter_Solve_Err (cuda_cpp_implicit_2nd_tori_rel_midp_nopushJ_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Solve_Err = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_init (cuda_pscmc_env *  pe ,cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct ));
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_get_xlen (){
	return  4 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_get_num_compute_units (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ){
	return  64 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_exec (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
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

	cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_cpp_implicit_2nd_tori_rel_midp_nopush_par" )
;
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_inoutput (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inoutput = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_xyzw (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_cu_cache (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_cu_xyzw (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_xoffset (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_yoffset (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_zoffset (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_fieldE (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_fieldB (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_fieldB1 (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_fielddB1 (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fielddB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_FoutJ (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJ = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_FoutJloop (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJloop = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_XLEN (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_YLEN (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_ZLEN (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_ovlp (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_numvec (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_num_ele (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_grid_cache_len (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_cu_cache_length (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_DELTA_X (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_DELTA_Y (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_DELTA_Z (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_Mass0 (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_Charge0 (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_Deltat (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_Tori_X0 (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Tori_X0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_scmc_set_parameter_Solve_Err (cuda_cpp_implicit_2nd_tori_rel_midp_nopush_par_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Solve_Err = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_init (cuda_pscmc_env *  pe ,cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_cpp_implicit_2nd_tori_rel_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_cpp_implicit_2nd_tori_rel_struct ));
}
int  cuda_cpp_implicit_2nd_tori_rel_get_xlen (){
	return  4 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_get_num_compute_units (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ){
	return  64 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_exec (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_cpp_implicit_2nd_tori_rel<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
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

	cuda_cpp_implicit_2nd_tori_rel<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->inoutput->d_data) , ((int * )kerstr->xyzw->d_data) , ((double * )kerstr->cu_cache->d_data) , ((int * )kerstr->cu_xyzw->d_data) , ((int * )kerstr->xoffset->d_data) , ((int * )kerstr->yoffset->d_data) , ((int * )kerstr->zoffset->d_data) , ((double * )kerstr->fieldE->d_data) , ((double * )kerstr->fieldB->d_data) , ((double * )kerstr->fieldB1->d_data) , ((double * )kerstr->fielddB1->d_data) , ((double * )kerstr->FoutJ->d_data) , ((double * )kerstr->FoutJloop->d_data) , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((long * )kerstr->grid_cache_len->h_data))[0] , (((long * )kerstr->cu_cache_length->h_data))[0] , (((double * )kerstr->DELTA_X->h_data))[0] , (((double * )kerstr->DELTA_Y->h_data))[0] , (((double * )kerstr->DELTA_Z->h_data))[0] , (((double * )kerstr->Mass0->h_data))[0] , (((double * )kerstr->Charge0->h_data))[0] , (((double * )kerstr->Deltat->h_data))[0] , (((double * )kerstr->Tori_X0->h_data))[0] , (((double * )kerstr->Solve_Err->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_cpp_implicit_2nd_tori_rel" )
;
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_inoutput (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inoutput = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_xyzw (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_cu_cache (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_cu_xyzw (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_xyzw = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_xoffset (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_yoffset (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_zoffset (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zoffset = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_fieldE (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldE = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_fieldB (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_fieldB1 (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fieldB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_fielddB1 (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->fielddB1 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_FoutJ (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJ = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_FoutJloop (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->FoutJloop = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_XLEN (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_YLEN (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_ZLEN (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_ovlp (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_numvec (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_num_ele (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_grid_cache_len (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->grid_cache_len = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_cu_cache_length (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cu_cache_length = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_DELTA_X (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_X = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_DELTA_Y (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Y = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_DELTA_Z (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->DELTA_Z = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_Mass0 (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Mass0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_Charge0 (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Charge0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_Deltat (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Deltat = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_Tori_X0 (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Tori_X0 = pm);
	return  0 ;
}
int  cuda_cpp_implicit_2nd_tori_rel_scmc_set_parameter_Solve_Err (cuda_cpp_implicit_2nd_tori_rel_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->Solve_Err = pm);
	return  0 ;
}
}