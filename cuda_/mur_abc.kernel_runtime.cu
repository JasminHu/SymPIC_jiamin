#include <stdio.h>

#include <stdlib.h>

#include "local_header.h"

#include "cuda_pscmc_inc.h"

#include "mur_abc.kernel_inc.h"

#include "mur_abc.kernel.cu"

extern"C"{
int  cuda_yee_setfix_xyz_init (cuda_pscmc_env *  pe ,cuda_yee_setfix_xyz_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_setfix_xyz_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_setfix_xyz_struct ));
}
int  cuda_yee_setfix_xyz_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_setfix_xyz_get_num_compute_units (cuda_yee_setfix_xyz_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_setfix_xyz_exec (cuda_yee_setfix_xyz_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_setfix_xyz<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_setfix_xyz<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_setfix_xyz" )
;
	return  0 ;
}
int  cuda_yee_setfix_xyz_scmc_set_parameter_outEB (cuda_yee_setfix_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_setfix_xyz_scmc_set_parameter_inEB (cuda_yee_setfix_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_setfix_xyz_scmc_set_parameter_cur_rankx (cuda_yee_setfix_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_setfix_xyz_scmc_set_parameter_cur_ranky (cuda_yee_setfix_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_setfix_xyz_scmc_set_parameter_cur_rankz (cuda_yee_setfix_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_setfix_xyz_scmc_set_parameter_y_cpu_core (cuda_yee_setfix_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_setfix_xyz_scmc_set_parameter_numvec (cuda_yee_setfix_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_setfix_xyz_scmc_set_parameter_XLEN (cuda_yee_setfix_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_xyz_scmc_set_parameter_YLEN (cuda_yee_setfix_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_xyz_scmc_set_parameter_ZLEN (cuda_yee_setfix_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_xyz_scmc_set_parameter_ovlp (cuda_yee_setfix_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_setfix_xyz_scmc_set_parameter_xblock (cuda_yee_setfix_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_xyz_scmc_set_parameter_yblock (cuda_yee_setfix_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_xyz_scmc_set_parameter_zblock (cuda_yee_setfix_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_xyz_scmc_set_parameter_num_ele (cuda_yee_setfix_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_setfix_xyz_scmc_set_parameter_damp_vars (cuda_yee_setfix_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_setfix_xyz_scmc_set_parameter_deltat (cuda_yee_setfix_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_damp_xyz_init (cuda_pscmc_env *  pe ,cuda_yee_damp_xyz_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_damp_xyz_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_damp_xyz_struct ));
}
int  cuda_yee_damp_xyz_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_damp_xyz_get_num_compute_units (cuda_yee_damp_xyz_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_damp_xyz_exec (cuda_yee_damp_xyz_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_damp_xyz<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_damp_xyz<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_damp_xyz" )
;
	return  0 ;
}
int  cuda_yee_damp_xyz_scmc_set_parameter_outEB (cuda_yee_damp_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_damp_xyz_scmc_set_parameter_inEB (cuda_yee_damp_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_damp_xyz_scmc_set_parameter_cur_rankx (cuda_yee_damp_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_damp_xyz_scmc_set_parameter_cur_ranky (cuda_yee_damp_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_damp_xyz_scmc_set_parameter_cur_rankz (cuda_yee_damp_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_damp_xyz_scmc_set_parameter_y_cpu_core (cuda_yee_damp_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_damp_xyz_scmc_set_parameter_numvec (cuda_yee_damp_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_damp_xyz_scmc_set_parameter_XLEN (cuda_yee_damp_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_xyz_scmc_set_parameter_YLEN (cuda_yee_damp_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_xyz_scmc_set_parameter_ZLEN (cuda_yee_damp_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_xyz_scmc_set_parameter_ovlp (cuda_yee_damp_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_damp_xyz_scmc_set_parameter_xblock (cuda_yee_damp_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_damp_xyz_scmc_set_parameter_yblock (cuda_yee_damp_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_damp_xyz_scmc_set_parameter_zblock (cuda_yee_damp_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_damp_xyz_scmc_set_parameter_num_ele (cuda_yee_damp_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_damp_xyz_scmc_set_parameter_damp_vars (cuda_yee_damp_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_damp_xyz_scmc_set_parameter_deltat (cuda_yee_damp_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_pec_xyz_init (cuda_pscmc_env *  pe ,cuda_yee_pec_xyz_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_pec_xyz_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_pec_xyz_struct ));
}
int  cuda_yee_pec_xyz_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_pec_xyz_get_num_compute_units (cuda_yee_pec_xyz_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_pec_xyz_exec (cuda_yee_pec_xyz_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_pec_xyz<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_pec_xyz<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_pec_xyz" )
;
	return  0 ;
}
int  cuda_yee_pec_xyz_scmc_set_parameter_outEB (cuda_yee_pec_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_pec_xyz_scmc_set_parameter_inEB (cuda_yee_pec_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_pec_xyz_scmc_set_parameter_cur_rankx (cuda_yee_pec_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_pec_xyz_scmc_set_parameter_cur_ranky (cuda_yee_pec_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_pec_xyz_scmc_set_parameter_cur_rankz (cuda_yee_pec_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_pec_xyz_scmc_set_parameter_y_cpu_core (cuda_yee_pec_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_pec_xyz_scmc_set_parameter_numvec (cuda_yee_pec_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_pec_xyz_scmc_set_parameter_XLEN (cuda_yee_pec_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_xyz_scmc_set_parameter_YLEN (cuda_yee_pec_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_xyz_scmc_set_parameter_ZLEN (cuda_yee_pec_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_xyz_scmc_set_parameter_ovlp (cuda_yee_pec_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_pec_xyz_scmc_set_parameter_xblock (cuda_yee_pec_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_pec_xyz_scmc_set_parameter_yblock (cuda_yee_pec_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_pec_xyz_scmc_set_parameter_zblock (cuda_yee_pec_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_pec_xyz_scmc_set_parameter_num_ele (cuda_yee_pec_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_pec_xyz_scmc_set_parameter_damp_vars (cuda_yee_pec_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_pec_xyz_scmc_set_parameter_deltat (cuda_yee_pec_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_abc_xyz_init (cuda_pscmc_env *  pe ,cuda_yee_abc_xyz_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_abc_xyz_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_abc_xyz_struct ));
}
int  cuda_yee_abc_xyz_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_abc_xyz_get_num_compute_units (cuda_yee_abc_xyz_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_abc_xyz_exec (cuda_yee_abc_xyz_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_abc_xyz<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_abc_xyz<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_abc_xyz" )
;
	return  0 ;
}
int  cuda_yee_abc_xyz_scmc_set_parameter_outEB (cuda_yee_abc_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_abc_xyz_scmc_set_parameter_inEB (cuda_yee_abc_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_abc_xyz_scmc_set_parameter_cur_rankx (cuda_yee_abc_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_abc_xyz_scmc_set_parameter_cur_ranky (cuda_yee_abc_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_abc_xyz_scmc_set_parameter_cur_rankz (cuda_yee_abc_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_abc_xyz_scmc_set_parameter_y_cpu_core (cuda_yee_abc_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_abc_xyz_scmc_set_parameter_numvec (cuda_yee_abc_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_abc_xyz_scmc_set_parameter_XLEN (cuda_yee_abc_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_xyz_scmc_set_parameter_YLEN (cuda_yee_abc_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_xyz_scmc_set_parameter_ZLEN (cuda_yee_abc_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_xyz_scmc_set_parameter_ovlp (cuda_yee_abc_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_abc_xyz_scmc_set_parameter_xblock (cuda_yee_abc_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_abc_xyz_scmc_set_parameter_yblock (cuda_yee_abc_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_abc_xyz_scmc_set_parameter_zblock (cuda_yee_abc_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_abc_xyz_scmc_set_parameter_num_ele (cuda_yee_abc_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_abc_xyz_scmc_set_parameter_damp_vars (cuda_yee_abc_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_abc_xyz_scmc_set_parameter_deltat (cuda_yee_abc_xyz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_setfix_yz_init (cuda_pscmc_env *  pe ,cuda_yee_setfix_yz_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_setfix_yz_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_setfix_yz_struct ));
}
int  cuda_yee_setfix_yz_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_setfix_yz_get_num_compute_units (cuda_yee_setfix_yz_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_setfix_yz_exec (cuda_yee_setfix_yz_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_setfix_yz<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_setfix_yz<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_setfix_yz" )
;
	return  0 ;
}
int  cuda_yee_setfix_yz_scmc_set_parameter_outEB (cuda_yee_setfix_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_setfix_yz_scmc_set_parameter_inEB (cuda_yee_setfix_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_setfix_yz_scmc_set_parameter_cur_rankx (cuda_yee_setfix_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_setfix_yz_scmc_set_parameter_cur_ranky (cuda_yee_setfix_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_setfix_yz_scmc_set_parameter_cur_rankz (cuda_yee_setfix_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_setfix_yz_scmc_set_parameter_y_cpu_core (cuda_yee_setfix_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_setfix_yz_scmc_set_parameter_numvec (cuda_yee_setfix_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_setfix_yz_scmc_set_parameter_XLEN (cuda_yee_setfix_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_yz_scmc_set_parameter_YLEN (cuda_yee_setfix_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_yz_scmc_set_parameter_ZLEN (cuda_yee_setfix_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_yz_scmc_set_parameter_ovlp (cuda_yee_setfix_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_setfix_yz_scmc_set_parameter_xblock (cuda_yee_setfix_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_yz_scmc_set_parameter_yblock (cuda_yee_setfix_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_yz_scmc_set_parameter_zblock (cuda_yee_setfix_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_yz_scmc_set_parameter_num_ele (cuda_yee_setfix_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_setfix_yz_scmc_set_parameter_damp_vars (cuda_yee_setfix_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_setfix_yz_scmc_set_parameter_deltat (cuda_yee_setfix_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_damp_yz_init (cuda_pscmc_env *  pe ,cuda_yee_damp_yz_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_damp_yz_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_damp_yz_struct ));
}
int  cuda_yee_damp_yz_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_damp_yz_get_num_compute_units (cuda_yee_damp_yz_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_damp_yz_exec (cuda_yee_damp_yz_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_damp_yz<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_damp_yz<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_damp_yz" )
;
	return  0 ;
}
int  cuda_yee_damp_yz_scmc_set_parameter_outEB (cuda_yee_damp_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_damp_yz_scmc_set_parameter_inEB (cuda_yee_damp_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_damp_yz_scmc_set_parameter_cur_rankx (cuda_yee_damp_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_damp_yz_scmc_set_parameter_cur_ranky (cuda_yee_damp_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_damp_yz_scmc_set_parameter_cur_rankz (cuda_yee_damp_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_damp_yz_scmc_set_parameter_y_cpu_core (cuda_yee_damp_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_damp_yz_scmc_set_parameter_numvec (cuda_yee_damp_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_damp_yz_scmc_set_parameter_XLEN (cuda_yee_damp_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_yz_scmc_set_parameter_YLEN (cuda_yee_damp_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_yz_scmc_set_parameter_ZLEN (cuda_yee_damp_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_yz_scmc_set_parameter_ovlp (cuda_yee_damp_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_damp_yz_scmc_set_parameter_xblock (cuda_yee_damp_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_damp_yz_scmc_set_parameter_yblock (cuda_yee_damp_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_damp_yz_scmc_set_parameter_zblock (cuda_yee_damp_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_damp_yz_scmc_set_parameter_num_ele (cuda_yee_damp_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_damp_yz_scmc_set_parameter_damp_vars (cuda_yee_damp_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_damp_yz_scmc_set_parameter_deltat (cuda_yee_damp_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_pec_yz_init (cuda_pscmc_env *  pe ,cuda_yee_pec_yz_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_pec_yz_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_pec_yz_struct ));
}
int  cuda_yee_pec_yz_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_pec_yz_get_num_compute_units (cuda_yee_pec_yz_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_pec_yz_exec (cuda_yee_pec_yz_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_pec_yz<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_pec_yz<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_pec_yz" )
;
	return  0 ;
}
int  cuda_yee_pec_yz_scmc_set_parameter_outEB (cuda_yee_pec_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_pec_yz_scmc_set_parameter_inEB (cuda_yee_pec_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_pec_yz_scmc_set_parameter_cur_rankx (cuda_yee_pec_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_pec_yz_scmc_set_parameter_cur_ranky (cuda_yee_pec_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_pec_yz_scmc_set_parameter_cur_rankz (cuda_yee_pec_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_pec_yz_scmc_set_parameter_y_cpu_core (cuda_yee_pec_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_pec_yz_scmc_set_parameter_numvec (cuda_yee_pec_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_pec_yz_scmc_set_parameter_XLEN (cuda_yee_pec_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_yz_scmc_set_parameter_YLEN (cuda_yee_pec_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_yz_scmc_set_parameter_ZLEN (cuda_yee_pec_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_yz_scmc_set_parameter_ovlp (cuda_yee_pec_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_pec_yz_scmc_set_parameter_xblock (cuda_yee_pec_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_pec_yz_scmc_set_parameter_yblock (cuda_yee_pec_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_pec_yz_scmc_set_parameter_zblock (cuda_yee_pec_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_pec_yz_scmc_set_parameter_num_ele (cuda_yee_pec_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_pec_yz_scmc_set_parameter_damp_vars (cuda_yee_pec_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_pec_yz_scmc_set_parameter_deltat (cuda_yee_pec_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_abc_yz_init (cuda_pscmc_env *  pe ,cuda_yee_abc_yz_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_abc_yz_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_abc_yz_struct ));
}
int  cuda_yee_abc_yz_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_abc_yz_get_num_compute_units (cuda_yee_abc_yz_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_abc_yz_exec (cuda_yee_abc_yz_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_abc_yz<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_abc_yz<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_abc_yz" )
;
	return  0 ;
}
int  cuda_yee_abc_yz_scmc_set_parameter_outEB (cuda_yee_abc_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_abc_yz_scmc_set_parameter_inEB (cuda_yee_abc_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_abc_yz_scmc_set_parameter_cur_rankx (cuda_yee_abc_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_abc_yz_scmc_set_parameter_cur_ranky (cuda_yee_abc_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_abc_yz_scmc_set_parameter_cur_rankz (cuda_yee_abc_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_abc_yz_scmc_set_parameter_y_cpu_core (cuda_yee_abc_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_abc_yz_scmc_set_parameter_numvec (cuda_yee_abc_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_abc_yz_scmc_set_parameter_XLEN (cuda_yee_abc_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_yz_scmc_set_parameter_YLEN (cuda_yee_abc_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_yz_scmc_set_parameter_ZLEN (cuda_yee_abc_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_yz_scmc_set_parameter_ovlp (cuda_yee_abc_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_abc_yz_scmc_set_parameter_xblock (cuda_yee_abc_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_abc_yz_scmc_set_parameter_yblock (cuda_yee_abc_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_abc_yz_scmc_set_parameter_zblock (cuda_yee_abc_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_abc_yz_scmc_set_parameter_num_ele (cuda_yee_abc_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_abc_yz_scmc_set_parameter_damp_vars (cuda_yee_abc_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_abc_yz_scmc_set_parameter_deltat (cuda_yee_abc_yz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_setfix_xz_init (cuda_pscmc_env *  pe ,cuda_yee_setfix_xz_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_setfix_xz_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_setfix_xz_struct ));
}
int  cuda_yee_setfix_xz_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_setfix_xz_get_num_compute_units (cuda_yee_setfix_xz_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_setfix_xz_exec (cuda_yee_setfix_xz_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_setfix_xz<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_setfix_xz<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_setfix_xz" )
;
	return  0 ;
}
int  cuda_yee_setfix_xz_scmc_set_parameter_outEB (cuda_yee_setfix_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_setfix_xz_scmc_set_parameter_inEB (cuda_yee_setfix_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_setfix_xz_scmc_set_parameter_cur_rankx (cuda_yee_setfix_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_setfix_xz_scmc_set_parameter_cur_ranky (cuda_yee_setfix_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_setfix_xz_scmc_set_parameter_cur_rankz (cuda_yee_setfix_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_setfix_xz_scmc_set_parameter_y_cpu_core (cuda_yee_setfix_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_setfix_xz_scmc_set_parameter_numvec (cuda_yee_setfix_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_setfix_xz_scmc_set_parameter_XLEN (cuda_yee_setfix_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_xz_scmc_set_parameter_YLEN (cuda_yee_setfix_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_xz_scmc_set_parameter_ZLEN (cuda_yee_setfix_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_xz_scmc_set_parameter_ovlp (cuda_yee_setfix_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_setfix_xz_scmc_set_parameter_xblock (cuda_yee_setfix_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_xz_scmc_set_parameter_yblock (cuda_yee_setfix_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_xz_scmc_set_parameter_zblock (cuda_yee_setfix_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_xz_scmc_set_parameter_num_ele (cuda_yee_setfix_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_setfix_xz_scmc_set_parameter_damp_vars (cuda_yee_setfix_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_setfix_xz_scmc_set_parameter_deltat (cuda_yee_setfix_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_damp_xz_init (cuda_pscmc_env *  pe ,cuda_yee_damp_xz_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_damp_xz_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_damp_xz_struct ));
}
int  cuda_yee_damp_xz_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_damp_xz_get_num_compute_units (cuda_yee_damp_xz_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_damp_xz_exec (cuda_yee_damp_xz_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_damp_xz<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_damp_xz<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_damp_xz" )
;
	return  0 ;
}
int  cuda_yee_damp_xz_scmc_set_parameter_outEB (cuda_yee_damp_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_damp_xz_scmc_set_parameter_inEB (cuda_yee_damp_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_damp_xz_scmc_set_parameter_cur_rankx (cuda_yee_damp_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_damp_xz_scmc_set_parameter_cur_ranky (cuda_yee_damp_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_damp_xz_scmc_set_parameter_cur_rankz (cuda_yee_damp_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_damp_xz_scmc_set_parameter_y_cpu_core (cuda_yee_damp_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_damp_xz_scmc_set_parameter_numvec (cuda_yee_damp_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_damp_xz_scmc_set_parameter_XLEN (cuda_yee_damp_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_xz_scmc_set_parameter_YLEN (cuda_yee_damp_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_xz_scmc_set_parameter_ZLEN (cuda_yee_damp_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_xz_scmc_set_parameter_ovlp (cuda_yee_damp_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_damp_xz_scmc_set_parameter_xblock (cuda_yee_damp_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_damp_xz_scmc_set_parameter_yblock (cuda_yee_damp_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_damp_xz_scmc_set_parameter_zblock (cuda_yee_damp_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_damp_xz_scmc_set_parameter_num_ele (cuda_yee_damp_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_damp_xz_scmc_set_parameter_damp_vars (cuda_yee_damp_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_damp_xz_scmc_set_parameter_deltat (cuda_yee_damp_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_pec_xz_init (cuda_pscmc_env *  pe ,cuda_yee_pec_xz_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_pec_xz_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_pec_xz_struct ));
}
int  cuda_yee_pec_xz_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_pec_xz_get_num_compute_units (cuda_yee_pec_xz_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_pec_xz_exec (cuda_yee_pec_xz_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_pec_xz<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_pec_xz<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_pec_xz" )
;
	return  0 ;
}
int  cuda_yee_pec_xz_scmc_set_parameter_outEB (cuda_yee_pec_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_pec_xz_scmc_set_parameter_inEB (cuda_yee_pec_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_pec_xz_scmc_set_parameter_cur_rankx (cuda_yee_pec_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_pec_xz_scmc_set_parameter_cur_ranky (cuda_yee_pec_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_pec_xz_scmc_set_parameter_cur_rankz (cuda_yee_pec_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_pec_xz_scmc_set_parameter_y_cpu_core (cuda_yee_pec_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_pec_xz_scmc_set_parameter_numvec (cuda_yee_pec_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_pec_xz_scmc_set_parameter_XLEN (cuda_yee_pec_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_xz_scmc_set_parameter_YLEN (cuda_yee_pec_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_xz_scmc_set_parameter_ZLEN (cuda_yee_pec_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_xz_scmc_set_parameter_ovlp (cuda_yee_pec_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_pec_xz_scmc_set_parameter_xblock (cuda_yee_pec_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_pec_xz_scmc_set_parameter_yblock (cuda_yee_pec_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_pec_xz_scmc_set_parameter_zblock (cuda_yee_pec_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_pec_xz_scmc_set_parameter_num_ele (cuda_yee_pec_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_pec_xz_scmc_set_parameter_damp_vars (cuda_yee_pec_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_pec_xz_scmc_set_parameter_deltat (cuda_yee_pec_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_abc_xz_init (cuda_pscmc_env *  pe ,cuda_yee_abc_xz_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_abc_xz_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_abc_xz_struct ));
}
int  cuda_yee_abc_xz_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_abc_xz_get_num_compute_units (cuda_yee_abc_xz_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_abc_xz_exec (cuda_yee_abc_xz_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_abc_xz<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_abc_xz<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_abc_xz" )
;
	return  0 ;
}
int  cuda_yee_abc_xz_scmc_set_parameter_outEB (cuda_yee_abc_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_abc_xz_scmc_set_parameter_inEB (cuda_yee_abc_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_abc_xz_scmc_set_parameter_cur_rankx (cuda_yee_abc_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_abc_xz_scmc_set_parameter_cur_ranky (cuda_yee_abc_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_abc_xz_scmc_set_parameter_cur_rankz (cuda_yee_abc_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_abc_xz_scmc_set_parameter_y_cpu_core (cuda_yee_abc_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_abc_xz_scmc_set_parameter_numvec (cuda_yee_abc_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_abc_xz_scmc_set_parameter_XLEN (cuda_yee_abc_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_xz_scmc_set_parameter_YLEN (cuda_yee_abc_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_xz_scmc_set_parameter_ZLEN (cuda_yee_abc_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_xz_scmc_set_parameter_ovlp (cuda_yee_abc_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_abc_xz_scmc_set_parameter_xblock (cuda_yee_abc_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_abc_xz_scmc_set_parameter_yblock (cuda_yee_abc_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_abc_xz_scmc_set_parameter_zblock (cuda_yee_abc_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_abc_xz_scmc_set_parameter_num_ele (cuda_yee_abc_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_abc_xz_scmc_set_parameter_damp_vars (cuda_yee_abc_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_abc_xz_scmc_set_parameter_deltat (cuda_yee_abc_xz_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_setfix_xy_init (cuda_pscmc_env *  pe ,cuda_yee_setfix_xy_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_setfix_xy_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_setfix_xy_struct ));
}
int  cuda_yee_setfix_xy_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_setfix_xy_get_num_compute_units (cuda_yee_setfix_xy_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_setfix_xy_exec (cuda_yee_setfix_xy_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_setfix_xy<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_setfix_xy<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_setfix_xy" )
;
	return  0 ;
}
int  cuda_yee_setfix_xy_scmc_set_parameter_outEB (cuda_yee_setfix_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_setfix_xy_scmc_set_parameter_inEB (cuda_yee_setfix_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_setfix_xy_scmc_set_parameter_cur_rankx (cuda_yee_setfix_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_setfix_xy_scmc_set_parameter_cur_ranky (cuda_yee_setfix_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_setfix_xy_scmc_set_parameter_cur_rankz (cuda_yee_setfix_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_setfix_xy_scmc_set_parameter_y_cpu_core (cuda_yee_setfix_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_setfix_xy_scmc_set_parameter_numvec (cuda_yee_setfix_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_setfix_xy_scmc_set_parameter_XLEN (cuda_yee_setfix_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_xy_scmc_set_parameter_YLEN (cuda_yee_setfix_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_xy_scmc_set_parameter_ZLEN (cuda_yee_setfix_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_xy_scmc_set_parameter_ovlp (cuda_yee_setfix_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_setfix_xy_scmc_set_parameter_xblock (cuda_yee_setfix_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_xy_scmc_set_parameter_yblock (cuda_yee_setfix_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_xy_scmc_set_parameter_zblock (cuda_yee_setfix_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_xy_scmc_set_parameter_num_ele (cuda_yee_setfix_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_setfix_xy_scmc_set_parameter_damp_vars (cuda_yee_setfix_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_setfix_xy_scmc_set_parameter_deltat (cuda_yee_setfix_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_damp_xy_init (cuda_pscmc_env *  pe ,cuda_yee_damp_xy_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_damp_xy_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_damp_xy_struct ));
}
int  cuda_yee_damp_xy_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_damp_xy_get_num_compute_units (cuda_yee_damp_xy_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_damp_xy_exec (cuda_yee_damp_xy_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_damp_xy<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_damp_xy<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_damp_xy" )
;
	return  0 ;
}
int  cuda_yee_damp_xy_scmc_set_parameter_outEB (cuda_yee_damp_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_damp_xy_scmc_set_parameter_inEB (cuda_yee_damp_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_damp_xy_scmc_set_parameter_cur_rankx (cuda_yee_damp_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_damp_xy_scmc_set_parameter_cur_ranky (cuda_yee_damp_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_damp_xy_scmc_set_parameter_cur_rankz (cuda_yee_damp_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_damp_xy_scmc_set_parameter_y_cpu_core (cuda_yee_damp_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_damp_xy_scmc_set_parameter_numvec (cuda_yee_damp_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_damp_xy_scmc_set_parameter_XLEN (cuda_yee_damp_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_xy_scmc_set_parameter_YLEN (cuda_yee_damp_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_xy_scmc_set_parameter_ZLEN (cuda_yee_damp_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_xy_scmc_set_parameter_ovlp (cuda_yee_damp_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_damp_xy_scmc_set_parameter_xblock (cuda_yee_damp_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_damp_xy_scmc_set_parameter_yblock (cuda_yee_damp_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_damp_xy_scmc_set_parameter_zblock (cuda_yee_damp_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_damp_xy_scmc_set_parameter_num_ele (cuda_yee_damp_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_damp_xy_scmc_set_parameter_damp_vars (cuda_yee_damp_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_damp_xy_scmc_set_parameter_deltat (cuda_yee_damp_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_pec_xy_init (cuda_pscmc_env *  pe ,cuda_yee_pec_xy_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_pec_xy_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_pec_xy_struct ));
}
int  cuda_yee_pec_xy_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_pec_xy_get_num_compute_units (cuda_yee_pec_xy_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_pec_xy_exec (cuda_yee_pec_xy_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_pec_xy<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_pec_xy<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_pec_xy" )
;
	return  0 ;
}
int  cuda_yee_pec_xy_scmc_set_parameter_outEB (cuda_yee_pec_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_pec_xy_scmc_set_parameter_inEB (cuda_yee_pec_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_pec_xy_scmc_set_parameter_cur_rankx (cuda_yee_pec_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_pec_xy_scmc_set_parameter_cur_ranky (cuda_yee_pec_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_pec_xy_scmc_set_parameter_cur_rankz (cuda_yee_pec_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_pec_xy_scmc_set_parameter_y_cpu_core (cuda_yee_pec_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_pec_xy_scmc_set_parameter_numvec (cuda_yee_pec_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_pec_xy_scmc_set_parameter_XLEN (cuda_yee_pec_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_xy_scmc_set_parameter_YLEN (cuda_yee_pec_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_xy_scmc_set_parameter_ZLEN (cuda_yee_pec_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_xy_scmc_set_parameter_ovlp (cuda_yee_pec_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_pec_xy_scmc_set_parameter_xblock (cuda_yee_pec_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_pec_xy_scmc_set_parameter_yblock (cuda_yee_pec_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_pec_xy_scmc_set_parameter_zblock (cuda_yee_pec_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_pec_xy_scmc_set_parameter_num_ele (cuda_yee_pec_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_pec_xy_scmc_set_parameter_damp_vars (cuda_yee_pec_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_pec_xy_scmc_set_parameter_deltat (cuda_yee_pec_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_abc_xy_init (cuda_pscmc_env *  pe ,cuda_yee_abc_xy_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_abc_xy_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_abc_xy_struct ));
}
int  cuda_yee_abc_xy_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_abc_xy_get_num_compute_units (cuda_yee_abc_xy_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_abc_xy_exec (cuda_yee_abc_xy_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_abc_xy<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_abc_xy<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_abc_xy" )
;
	return  0 ;
}
int  cuda_yee_abc_xy_scmc_set_parameter_outEB (cuda_yee_abc_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_abc_xy_scmc_set_parameter_inEB (cuda_yee_abc_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_abc_xy_scmc_set_parameter_cur_rankx (cuda_yee_abc_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_abc_xy_scmc_set_parameter_cur_ranky (cuda_yee_abc_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_abc_xy_scmc_set_parameter_cur_rankz (cuda_yee_abc_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_abc_xy_scmc_set_parameter_y_cpu_core (cuda_yee_abc_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_abc_xy_scmc_set_parameter_numvec (cuda_yee_abc_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_abc_xy_scmc_set_parameter_XLEN (cuda_yee_abc_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_xy_scmc_set_parameter_YLEN (cuda_yee_abc_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_xy_scmc_set_parameter_ZLEN (cuda_yee_abc_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_xy_scmc_set_parameter_ovlp (cuda_yee_abc_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_abc_xy_scmc_set_parameter_xblock (cuda_yee_abc_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_abc_xy_scmc_set_parameter_yblock (cuda_yee_abc_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_abc_xy_scmc_set_parameter_zblock (cuda_yee_abc_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_abc_xy_scmc_set_parameter_num_ele (cuda_yee_abc_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_abc_xy_scmc_set_parameter_damp_vars (cuda_yee_abc_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_abc_xy_scmc_set_parameter_deltat (cuda_yee_abc_xy_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_setfix_z_init (cuda_pscmc_env *  pe ,cuda_yee_setfix_z_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_setfix_z_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_setfix_z_struct ));
}
int  cuda_yee_setfix_z_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_setfix_z_get_num_compute_units (cuda_yee_setfix_z_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_setfix_z_exec (cuda_yee_setfix_z_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_setfix_z<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_setfix_z<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_setfix_z" )
;
	return  0 ;
}
int  cuda_yee_setfix_z_scmc_set_parameter_outEB (cuda_yee_setfix_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_setfix_z_scmc_set_parameter_inEB (cuda_yee_setfix_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_setfix_z_scmc_set_parameter_cur_rankx (cuda_yee_setfix_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_setfix_z_scmc_set_parameter_cur_ranky (cuda_yee_setfix_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_setfix_z_scmc_set_parameter_cur_rankz (cuda_yee_setfix_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_setfix_z_scmc_set_parameter_y_cpu_core (cuda_yee_setfix_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_setfix_z_scmc_set_parameter_numvec (cuda_yee_setfix_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_setfix_z_scmc_set_parameter_XLEN (cuda_yee_setfix_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_z_scmc_set_parameter_YLEN (cuda_yee_setfix_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_z_scmc_set_parameter_ZLEN (cuda_yee_setfix_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_z_scmc_set_parameter_ovlp (cuda_yee_setfix_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_setfix_z_scmc_set_parameter_xblock (cuda_yee_setfix_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_z_scmc_set_parameter_yblock (cuda_yee_setfix_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_z_scmc_set_parameter_zblock (cuda_yee_setfix_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_z_scmc_set_parameter_num_ele (cuda_yee_setfix_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_setfix_z_scmc_set_parameter_damp_vars (cuda_yee_setfix_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_setfix_z_scmc_set_parameter_deltat (cuda_yee_setfix_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_damp_z_init (cuda_pscmc_env *  pe ,cuda_yee_damp_z_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_damp_z_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_damp_z_struct ));
}
int  cuda_yee_damp_z_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_damp_z_get_num_compute_units (cuda_yee_damp_z_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_damp_z_exec (cuda_yee_damp_z_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_damp_z<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_damp_z<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_damp_z" )
;
	return  0 ;
}
int  cuda_yee_damp_z_scmc_set_parameter_outEB (cuda_yee_damp_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_damp_z_scmc_set_parameter_inEB (cuda_yee_damp_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_damp_z_scmc_set_parameter_cur_rankx (cuda_yee_damp_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_damp_z_scmc_set_parameter_cur_ranky (cuda_yee_damp_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_damp_z_scmc_set_parameter_cur_rankz (cuda_yee_damp_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_damp_z_scmc_set_parameter_y_cpu_core (cuda_yee_damp_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_damp_z_scmc_set_parameter_numvec (cuda_yee_damp_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_damp_z_scmc_set_parameter_XLEN (cuda_yee_damp_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_z_scmc_set_parameter_YLEN (cuda_yee_damp_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_z_scmc_set_parameter_ZLEN (cuda_yee_damp_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_z_scmc_set_parameter_ovlp (cuda_yee_damp_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_damp_z_scmc_set_parameter_xblock (cuda_yee_damp_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_damp_z_scmc_set_parameter_yblock (cuda_yee_damp_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_damp_z_scmc_set_parameter_zblock (cuda_yee_damp_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_damp_z_scmc_set_parameter_num_ele (cuda_yee_damp_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_damp_z_scmc_set_parameter_damp_vars (cuda_yee_damp_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_damp_z_scmc_set_parameter_deltat (cuda_yee_damp_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_pec_z_init (cuda_pscmc_env *  pe ,cuda_yee_pec_z_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_pec_z_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_pec_z_struct ));
}
int  cuda_yee_pec_z_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_pec_z_get_num_compute_units (cuda_yee_pec_z_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_pec_z_exec (cuda_yee_pec_z_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_pec_z<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_pec_z<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_pec_z" )
;
	return  0 ;
}
int  cuda_yee_pec_z_scmc_set_parameter_outEB (cuda_yee_pec_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_pec_z_scmc_set_parameter_inEB (cuda_yee_pec_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_pec_z_scmc_set_parameter_cur_rankx (cuda_yee_pec_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_pec_z_scmc_set_parameter_cur_ranky (cuda_yee_pec_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_pec_z_scmc_set_parameter_cur_rankz (cuda_yee_pec_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_pec_z_scmc_set_parameter_y_cpu_core (cuda_yee_pec_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_pec_z_scmc_set_parameter_numvec (cuda_yee_pec_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_pec_z_scmc_set_parameter_XLEN (cuda_yee_pec_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_z_scmc_set_parameter_YLEN (cuda_yee_pec_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_z_scmc_set_parameter_ZLEN (cuda_yee_pec_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_z_scmc_set_parameter_ovlp (cuda_yee_pec_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_pec_z_scmc_set_parameter_xblock (cuda_yee_pec_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_pec_z_scmc_set_parameter_yblock (cuda_yee_pec_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_pec_z_scmc_set_parameter_zblock (cuda_yee_pec_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_pec_z_scmc_set_parameter_num_ele (cuda_yee_pec_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_pec_z_scmc_set_parameter_damp_vars (cuda_yee_pec_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_pec_z_scmc_set_parameter_deltat (cuda_yee_pec_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_abc_z_init (cuda_pscmc_env *  pe ,cuda_yee_abc_z_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_abc_z_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_abc_z_struct ));
}
int  cuda_yee_abc_z_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_abc_z_get_num_compute_units (cuda_yee_abc_z_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_abc_z_exec (cuda_yee_abc_z_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_abc_z<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_abc_z<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_abc_z" )
;
	return  0 ;
}
int  cuda_yee_abc_z_scmc_set_parameter_outEB (cuda_yee_abc_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_abc_z_scmc_set_parameter_inEB (cuda_yee_abc_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_abc_z_scmc_set_parameter_cur_rankx (cuda_yee_abc_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_abc_z_scmc_set_parameter_cur_ranky (cuda_yee_abc_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_abc_z_scmc_set_parameter_cur_rankz (cuda_yee_abc_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_abc_z_scmc_set_parameter_y_cpu_core (cuda_yee_abc_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_abc_z_scmc_set_parameter_numvec (cuda_yee_abc_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_abc_z_scmc_set_parameter_XLEN (cuda_yee_abc_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_z_scmc_set_parameter_YLEN (cuda_yee_abc_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_z_scmc_set_parameter_ZLEN (cuda_yee_abc_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_z_scmc_set_parameter_ovlp (cuda_yee_abc_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_abc_z_scmc_set_parameter_xblock (cuda_yee_abc_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_abc_z_scmc_set_parameter_yblock (cuda_yee_abc_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_abc_z_scmc_set_parameter_zblock (cuda_yee_abc_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_abc_z_scmc_set_parameter_num_ele (cuda_yee_abc_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_abc_z_scmc_set_parameter_damp_vars (cuda_yee_abc_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_abc_z_scmc_set_parameter_deltat (cuda_yee_abc_z_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_setfix_y_init (cuda_pscmc_env *  pe ,cuda_yee_setfix_y_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_setfix_y_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_setfix_y_struct ));
}
int  cuda_yee_setfix_y_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_setfix_y_get_num_compute_units (cuda_yee_setfix_y_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_setfix_y_exec (cuda_yee_setfix_y_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_setfix_y<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_setfix_y<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_setfix_y" )
;
	return  0 ;
}
int  cuda_yee_setfix_y_scmc_set_parameter_outEB (cuda_yee_setfix_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_setfix_y_scmc_set_parameter_inEB (cuda_yee_setfix_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_setfix_y_scmc_set_parameter_cur_rankx (cuda_yee_setfix_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_setfix_y_scmc_set_parameter_cur_ranky (cuda_yee_setfix_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_setfix_y_scmc_set_parameter_cur_rankz (cuda_yee_setfix_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_setfix_y_scmc_set_parameter_y_cpu_core (cuda_yee_setfix_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_setfix_y_scmc_set_parameter_numvec (cuda_yee_setfix_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_setfix_y_scmc_set_parameter_XLEN (cuda_yee_setfix_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_y_scmc_set_parameter_YLEN (cuda_yee_setfix_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_y_scmc_set_parameter_ZLEN (cuda_yee_setfix_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_y_scmc_set_parameter_ovlp (cuda_yee_setfix_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_setfix_y_scmc_set_parameter_xblock (cuda_yee_setfix_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_y_scmc_set_parameter_yblock (cuda_yee_setfix_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_y_scmc_set_parameter_zblock (cuda_yee_setfix_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_y_scmc_set_parameter_num_ele (cuda_yee_setfix_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_setfix_y_scmc_set_parameter_damp_vars (cuda_yee_setfix_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_setfix_y_scmc_set_parameter_deltat (cuda_yee_setfix_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_damp_y_init (cuda_pscmc_env *  pe ,cuda_yee_damp_y_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_damp_y_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_damp_y_struct ));
}
int  cuda_yee_damp_y_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_damp_y_get_num_compute_units (cuda_yee_damp_y_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_damp_y_exec (cuda_yee_damp_y_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_damp_y<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_damp_y<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_damp_y" )
;
	return  0 ;
}
int  cuda_yee_damp_y_scmc_set_parameter_outEB (cuda_yee_damp_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_damp_y_scmc_set_parameter_inEB (cuda_yee_damp_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_damp_y_scmc_set_parameter_cur_rankx (cuda_yee_damp_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_damp_y_scmc_set_parameter_cur_ranky (cuda_yee_damp_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_damp_y_scmc_set_parameter_cur_rankz (cuda_yee_damp_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_damp_y_scmc_set_parameter_y_cpu_core (cuda_yee_damp_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_damp_y_scmc_set_parameter_numvec (cuda_yee_damp_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_damp_y_scmc_set_parameter_XLEN (cuda_yee_damp_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_y_scmc_set_parameter_YLEN (cuda_yee_damp_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_y_scmc_set_parameter_ZLEN (cuda_yee_damp_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_y_scmc_set_parameter_ovlp (cuda_yee_damp_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_damp_y_scmc_set_parameter_xblock (cuda_yee_damp_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_damp_y_scmc_set_parameter_yblock (cuda_yee_damp_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_damp_y_scmc_set_parameter_zblock (cuda_yee_damp_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_damp_y_scmc_set_parameter_num_ele (cuda_yee_damp_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_damp_y_scmc_set_parameter_damp_vars (cuda_yee_damp_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_damp_y_scmc_set_parameter_deltat (cuda_yee_damp_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_pec_y_init (cuda_pscmc_env *  pe ,cuda_yee_pec_y_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_pec_y_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_pec_y_struct ));
}
int  cuda_yee_pec_y_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_pec_y_get_num_compute_units (cuda_yee_pec_y_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_pec_y_exec (cuda_yee_pec_y_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_pec_y<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_pec_y<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_pec_y" )
;
	return  0 ;
}
int  cuda_yee_pec_y_scmc_set_parameter_outEB (cuda_yee_pec_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_pec_y_scmc_set_parameter_inEB (cuda_yee_pec_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_pec_y_scmc_set_parameter_cur_rankx (cuda_yee_pec_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_pec_y_scmc_set_parameter_cur_ranky (cuda_yee_pec_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_pec_y_scmc_set_parameter_cur_rankz (cuda_yee_pec_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_pec_y_scmc_set_parameter_y_cpu_core (cuda_yee_pec_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_pec_y_scmc_set_parameter_numvec (cuda_yee_pec_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_pec_y_scmc_set_parameter_XLEN (cuda_yee_pec_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_y_scmc_set_parameter_YLEN (cuda_yee_pec_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_y_scmc_set_parameter_ZLEN (cuda_yee_pec_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_y_scmc_set_parameter_ovlp (cuda_yee_pec_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_pec_y_scmc_set_parameter_xblock (cuda_yee_pec_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_pec_y_scmc_set_parameter_yblock (cuda_yee_pec_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_pec_y_scmc_set_parameter_zblock (cuda_yee_pec_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_pec_y_scmc_set_parameter_num_ele (cuda_yee_pec_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_pec_y_scmc_set_parameter_damp_vars (cuda_yee_pec_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_pec_y_scmc_set_parameter_deltat (cuda_yee_pec_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_abc_y_init (cuda_pscmc_env *  pe ,cuda_yee_abc_y_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_abc_y_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_abc_y_struct ));
}
int  cuda_yee_abc_y_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_abc_y_get_num_compute_units (cuda_yee_abc_y_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_abc_y_exec (cuda_yee_abc_y_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_abc_y<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_abc_y<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_abc_y" )
;
	return  0 ;
}
int  cuda_yee_abc_y_scmc_set_parameter_outEB (cuda_yee_abc_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_abc_y_scmc_set_parameter_inEB (cuda_yee_abc_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_abc_y_scmc_set_parameter_cur_rankx (cuda_yee_abc_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_abc_y_scmc_set_parameter_cur_ranky (cuda_yee_abc_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_abc_y_scmc_set_parameter_cur_rankz (cuda_yee_abc_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_abc_y_scmc_set_parameter_y_cpu_core (cuda_yee_abc_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_abc_y_scmc_set_parameter_numvec (cuda_yee_abc_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_abc_y_scmc_set_parameter_XLEN (cuda_yee_abc_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_y_scmc_set_parameter_YLEN (cuda_yee_abc_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_y_scmc_set_parameter_ZLEN (cuda_yee_abc_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_y_scmc_set_parameter_ovlp (cuda_yee_abc_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_abc_y_scmc_set_parameter_xblock (cuda_yee_abc_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_abc_y_scmc_set_parameter_yblock (cuda_yee_abc_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_abc_y_scmc_set_parameter_zblock (cuda_yee_abc_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_abc_y_scmc_set_parameter_num_ele (cuda_yee_abc_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_abc_y_scmc_set_parameter_damp_vars (cuda_yee_abc_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_abc_y_scmc_set_parameter_deltat (cuda_yee_abc_y_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_setfix_x_init (cuda_pscmc_env *  pe ,cuda_yee_setfix_x_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_setfix_x_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_setfix_x_struct ));
}
int  cuda_yee_setfix_x_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_setfix_x_get_num_compute_units (cuda_yee_setfix_x_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_setfix_x_exec (cuda_yee_setfix_x_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_setfix_x<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_setfix_x<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_setfix_x" )
;
	return  0 ;
}
int  cuda_yee_setfix_x_scmc_set_parameter_outEB (cuda_yee_setfix_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_setfix_x_scmc_set_parameter_inEB (cuda_yee_setfix_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_setfix_x_scmc_set_parameter_cur_rankx (cuda_yee_setfix_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_setfix_x_scmc_set_parameter_cur_ranky (cuda_yee_setfix_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_setfix_x_scmc_set_parameter_cur_rankz (cuda_yee_setfix_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_setfix_x_scmc_set_parameter_y_cpu_core (cuda_yee_setfix_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_setfix_x_scmc_set_parameter_numvec (cuda_yee_setfix_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_setfix_x_scmc_set_parameter_XLEN (cuda_yee_setfix_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_x_scmc_set_parameter_YLEN (cuda_yee_setfix_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_x_scmc_set_parameter_ZLEN (cuda_yee_setfix_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix_x_scmc_set_parameter_ovlp (cuda_yee_setfix_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_setfix_x_scmc_set_parameter_xblock (cuda_yee_setfix_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_x_scmc_set_parameter_yblock (cuda_yee_setfix_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_x_scmc_set_parameter_zblock (cuda_yee_setfix_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_setfix_x_scmc_set_parameter_num_ele (cuda_yee_setfix_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_setfix_x_scmc_set_parameter_damp_vars (cuda_yee_setfix_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_setfix_x_scmc_set_parameter_deltat (cuda_yee_setfix_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_damp_x_init (cuda_pscmc_env *  pe ,cuda_yee_damp_x_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_damp_x_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_damp_x_struct ));
}
int  cuda_yee_damp_x_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_damp_x_get_num_compute_units (cuda_yee_damp_x_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_damp_x_exec (cuda_yee_damp_x_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_damp_x<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_damp_x<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_damp_x" )
;
	return  0 ;
}
int  cuda_yee_damp_x_scmc_set_parameter_outEB (cuda_yee_damp_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_damp_x_scmc_set_parameter_inEB (cuda_yee_damp_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_damp_x_scmc_set_parameter_cur_rankx (cuda_yee_damp_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_damp_x_scmc_set_parameter_cur_ranky (cuda_yee_damp_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_damp_x_scmc_set_parameter_cur_rankz (cuda_yee_damp_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_damp_x_scmc_set_parameter_y_cpu_core (cuda_yee_damp_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_damp_x_scmc_set_parameter_numvec (cuda_yee_damp_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_damp_x_scmc_set_parameter_XLEN (cuda_yee_damp_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_x_scmc_set_parameter_YLEN (cuda_yee_damp_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_x_scmc_set_parameter_ZLEN (cuda_yee_damp_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_damp_x_scmc_set_parameter_ovlp (cuda_yee_damp_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_damp_x_scmc_set_parameter_xblock (cuda_yee_damp_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_damp_x_scmc_set_parameter_yblock (cuda_yee_damp_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_damp_x_scmc_set_parameter_zblock (cuda_yee_damp_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_damp_x_scmc_set_parameter_num_ele (cuda_yee_damp_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_damp_x_scmc_set_parameter_damp_vars (cuda_yee_damp_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_damp_x_scmc_set_parameter_deltat (cuda_yee_damp_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_pec_x_init (cuda_pscmc_env *  pe ,cuda_yee_pec_x_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_pec_x_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_pec_x_struct ));
}
int  cuda_yee_pec_x_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_pec_x_get_num_compute_units (cuda_yee_pec_x_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_pec_x_exec (cuda_yee_pec_x_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_pec_x<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_pec_x<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_pec_x" )
;
	return  0 ;
}
int  cuda_yee_pec_x_scmc_set_parameter_outEB (cuda_yee_pec_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_pec_x_scmc_set_parameter_inEB (cuda_yee_pec_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_pec_x_scmc_set_parameter_cur_rankx (cuda_yee_pec_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_pec_x_scmc_set_parameter_cur_ranky (cuda_yee_pec_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_pec_x_scmc_set_parameter_cur_rankz (cuda_yee_pec_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_pec_x_scmc_set_parameter_y_cpu_core (cuda_yee_pec_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_pec_x_scmc_set_parameter_numvec (cuda_yee_pec_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_pec_x_scmc_set_parameter_XLEN (cuda_yee_pec_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_x_scmc_set_parameter_YLEN (cuda_yee_pec_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_x_scmc_set_parameter_ZLEN (cuda_yee_pec_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_pec_x_scmc_set_parameter_ovlp (cuda_yee_pec_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_pec_x_scmc_set_parameter_xblock (cuda_yee_pec_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_pec_x_scmc_set_parameter_yblock (cuda_yee_pec_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_pec_x_scmc_set_parameter_zblock (cuda_yee_pec_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_pec_x_scmc_set_parameter_num_ele (cuda_yee_pec_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_pec_x_scmc_set_parameter_damp_vars (cuda_yee_pec_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_pec_x_scmc_set_parameter_deltat (cuda_yee_pec_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_abc_x_init (cuda_pscmc_env *  pe ,cuda_yee_abc_x_struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_abc_x_get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_abc_x_struct ));
}
int  cuda_yee_abc_x_get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_abc_x_get_num_compute_units (cuda_yee_abc_x_struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_abc_x_exec (cuda_yee_abc_x_struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_abc_x<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_abc_x<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_abc_x" )
;
	return  0 ;
}
int  cuda_yee_abc_x_scmc_set_parameter_outEB (cuda_yee_abc_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_abc_x_scmc_set_parameter_inEB (cuda_yee_abc_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_abc_x_scmc_set_parameter_cur_rankx (cuda_yee_abc_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_abc_x_scmc_set_parameter_cur_ranky (cuda_yee_abc_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_abc_x_scmc_set_parameter_cur_rankz (cuda_yee_abc_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_abc_x_scmc_set_parameter_y_cpu_core (cuda_yee_abc_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_abc_x_scmc_set_parameter_numvec (cuda_yee_abc_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_abc_x_scmc_set_parameter_XLEN (cuda_yee_abc_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_x_scmc_set_parameter_YLEN (cuda_yee_abc_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_x_scmc_set_parameter_ZLEN (cuda_yee_abc_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_abc_x_scmc_set_parameter_ovlp (cuda_yee_abc_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_abc_x_scmc_set_parameter_xblock (cuda_yee_abc_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_abc_x_scmc_set_parameter_yblock (cuda_yee_abc_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_abc_x_scmc_set_parameter_zblock (cuda_yee_abc_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_abc_x_scmc_set_parameter_num_ele (cuda_yee_abc_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_abc_x_scmc_set_parameter_damp_vars (cuda_yee_abc_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_abc_x_scmc_set_parameter_deltat (cuda_yee_abc_x_struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_setfix__init (cuda_pscmc_env *  pe ,cuda_yee_setfix__struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_setfix__get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_setfix__struct ));
}
int  cuda_yee_setfix__get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_setfix__get_num_compute_units (cuda_yee_setfix__struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_setfix__exec (cuda_yee_setfix__struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_setfix_<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_setfix_<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_setfix_" )
;
	return  0 ;
}
int  cuda_yee_setfix__scmc_set_parameter_outEB (cuda_yee_setfix__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_setfix__scmc_set_parameter_inEB (cuda_yee_setfix__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_setfix__scmc_set_parameter_cur_rankx (cuda_yee_setfix__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_setfix__scmc_set_parameter_cur_ranky (cuda_yee_setfix__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_setfix__scmc_set_parameter_cur_rankz (cuda_yee_setfix__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_setfix__scmc_set_parameter_y_cpu_core (cuda_yee_setfix__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_setfix__scmc_set_parameter_numvec (cuda_yee_setfix__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_setfix__scmc_set_parameter_XLEN (cuda_yee_setfix__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix__scmc_set_parameter_YLEN (cuda_yee_setfix__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix__scmc_set_parameter_ZLEN (cuda_yee_setfix__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_setfix__scmc_set_parameter_ovlp (cuda_yee_setfix__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_setfix__scmc_set_parameter_xblock (cuda_yee_setfix__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_setfix__scmc_set_parameter_yblock (cuda_yee_setfix__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_setfix__scmc_set_parameter_zblock (cuda_yee_setfix__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_setfix__scmc_set_parameter_num_ele (cuda_yee_setfix__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_setfix__scmc_set_parameter_damp_vars (cuda_yee_setfix__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_setfix__scmc_set_parameter_deltat (cuda_yee_setfix__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_damp__init (cuda_pscmc_env *  pe ,cuda_yee_damp__struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_damp__get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_damp__struct ));
}
int  cuda_yee_damp__get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_damp__get_num_compute_units (cuda_yee_damp__struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_damp__exec (cuda_yee_damp__struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_damp_<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_damp_<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_damp_" )
;
	return  0 ;
}
int  cuda_yee_damp__scmc_set_parameter_outEB (cuda_yee_damp__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_damp__scmc_set_parameter_inEB (cuda_yee_damp__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_damp__scmc_set_parameter_cur_rankx (cuda_yee_damp__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_damp__scmc_set_parameter_cur_ranky (cuda_yee_damp__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_damp__scmc_set_parameter_cur_rankz (cuda_yee_damp__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_damp__scmc_set_parameter_y_cpu_core (cuda_yee_damp__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_damp__scmc_set_parameter_numvec (cuda_yee_damp__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_damp__scmc_set_parameter_XLEN (cuda_yee_damp__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_damp__scmc_set_parameter_YLEN (cuda_yee_damp__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_damp__scmc_set_parameter_ZLEN (cuda_yee_damp__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_damp__scmc_set_parameter_ovlp (cuda_yee_damp__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_damp__scmc_set_parameter_xblock (cuda_yee_damp__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_damp__scmc_set_parameter_yblock (cuda_yee_damp__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_damp__scmc_set_parameter_zblock (cuda_yee_damp__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_damp__scmc_set_parameter_num_ele (cuda_yee_damp__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_damp__scmc_set_parameter_damp_vars (cuda_yee_damp__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_damp__scmc_set_parameter_deltat (cuda_yee_damp__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_pec__init (cuda_pscmc_env *  pe ,cuda_yee_pec__struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_pec__get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_pec__struct ));
}
int  cuda_yee_pec__get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_pec__get_num_compute_units (cuda_yee_pec__struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_pec__exec (cuda_yee_pec__struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_pec_<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_pec_<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_pec_" )
;
	return  0 ;
}
int  cuda_yee_pec__scmc_set_parameter_outEB (cuda_yee_pec__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_pec__scmc_set_parameter_inEB (cuda_yee_pec__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_pec__scmc_set_parameter_cur_rankx (cuda_yee_pec__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_pec__scmc_set_parameter_cur_ranky (cuda_yee_pec__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_pec__scmc_set_parameter_cur_rankz (cuda_yee_pec__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_pec__scmc_set_parameter_y_cpu_core (cuda_yee_pec__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_pec__scmc_set_parameter_numvec (cuda_yee_pec__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_pec__scmc_set_parameter_XLEN (cuda_yee_pec__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_pec__scmc_set_parameter_YLEN (cuda_yee_pec__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_pec__scmc_set_parameter_ZLEN (cuda_yee_pec__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_pec__scmc_set_parameter_ovlp (cuda_yee_pec__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_pec__scmc_set_parameter_xblock (cuda_yee_pec__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_pec__scmc_set_parameter_yblock (cuda_yee_pec__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_pec__scmc_set_parameter_zblock (cuda_yee_pec__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_pec__scmc_set_parameter_num_ele (cuda_yee_pec__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_pec__scmc_set_parameter_damp_vars (cuda_yee_pec__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_pec__scmc_set_parameter_deltat (cuda_yee_pec__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
int  cuda_yee_abc__init (cuda_pscmc_env *  pe ,cuda_yee_abc__struct *  kerstr ){
(	( kerstr )->pe
 = pe);
	return  0 ;
}
void  cuda_yee_abc__get_struct_len (size_t *  len ){
((len)[0] = sizeof(cuda_yee_abc__struct ));
}
int  cuda_yee_abc__get_xlen (){
	return  IDX_OPT_MAX ;
}
int  cuda_yee_abc__get_num_compute_units (cuda_yee_abc__struct *  kerstr ){
	return  64 ;
}
int  cuda_yee_abc__exec (cuda_yee_abc__struct *  kerstr ,long  scmc_internal_g_xlen ,long  scmc_internal_g_ylen ){
	cudaSetDevice ( 	( kerstr->pe )->device_id
 )
;
	if (  	(  scmc_internal_g_ylen < 65536 )
  ){  
			cuda_yee_abc_<<<scmc_internal_g_ylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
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

	cuda_yee_abc_<<<multiylen,scmc_internal_g_xlen>>> ( ((double * )kerstr->outEB->d_data) , ((double * )kerstr->inEB->d_data) , ((int * )kerstr->cur_rankx->d_data) , ((int * )kerstr->cur_ranky->d_data) , ((int * )kerstr->cur_rankz->d_data) , (((long * )kerstr->y_cpu_core->h_data))[0] , (((long * )kerstr->numvec->h_data))[0] , (((long * )kerstr->XLEN->h_data))[0] , (((long * )kerstr->YLEN->h_data))[0] , (((long * )kerstr->ZLEN->h_data))[0] , (((int * )kerstr->ovlp->h_data))[0] , (((long * )kerstr->xblock->h_data))[0] , (((long * )kerstr->yblock->h_data))[0] , (((long * )kerstr->zblock->h_data))[0] , (((int * )kerstr->num_ele->h_data))[0] , (((double * )kerstr->damp_vars->h_data))[0] , (((double * )kerstr->deltat->h_data))[0] )
;

	 }

	cudaError_t  err = 	cudaGetLastError (  )
 ;

	ERROPT ( err , "Error in execcuda_yee_abc_" )
;
	return  0 ;
}
int  cuda_yee_abc__scmc_set_parameter_outEB (cuda_yee_abc__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->outEB = pm);
	return  0 ;
}
int  cuda_yee_abc__scmc_set_parameter_inEB (cuda_yee_abc__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->inEB = pm);
	return  0 ;
}
int  cuda_yee_abc__scmc_set_parameter_cur_rankx (cuda_yee_abc__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankx = pm);
	return  0 ;
}
int  cuda_yee_abc__scmc_set_parameter_cur_ranky (cuda_yee_abc__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_ranky = pm);
	return  0 ;
}
int  cuda_yee_abc__scmc_set_parameter_cur_rankz (cuda_yee_abc__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->cur_rankz = pm);
	return  0 ;
}
int  cuda_yee_abc__scmc_set_parameter_y_cpu_core (cuda_yee_abc__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->y_cpu_core = pm);
	return  0 ;
}
int  cuda_yee_abc__scmc_set_parameter_numvec (cuda_yee_abc__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->numvec = pm);
	return  0 ;
}
int  cuda_yee_abc__scmc_set_parameter_XLEN (cuda_yee_abc__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->XLEN = pm);
	return  0 ;
}
int  cuda_yee_abc__scmc_set_parameter_YLEN (cuda_yee_abc__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->YLEN = pm);
	return  0 ;
}
int  cuda_yee_abc__scmc_set_parameter_ZLEN (cuda_yee_abc__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ZLEN = pm);
	return  0 ;
}
int  cuda_yee_abc__scmc_set_parameter_ovlp (cuda_yee_abc__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->ovlp = pm);
	return  0 ;
}
int  cuda_yee_abc__scmc_set_parameter_xblock (cuda_yee_abc__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->xblock = pm);
	return  0 ;
}
int  cuda_yee_abc__scmc_set_parameter_yblock (cuda_yee_abc__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->yblock = pm);
	return  0 ;
}
int  cuda_yee_abc__scmc_set_parameter_zblock (cuda_yee_abc__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->zblock = pm);
	return  0 ;
}
int  cuda_yee_abc__scmc_set_parameter_num_ele (cuda_yee_abc__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->num_ele = pm);
	return  0 ;
}
int  cuda_yee_abc__scmc_set_parameter_damp_vars (cuda_yee_abc__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->damp_vars = pm);
	return  0 ;
}
int  cuda_yee_abc__scmc_set_parameter_deltat (cuda_yee_abc__struct *  kerstr ,cuda_pscmc_mem *  pm ){
(kerstr->deltat = pm);
	return  0 ;
}
}