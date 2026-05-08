
#include <math.h>
#include <assert.h>
#include <stdio.h>
#define IDX_OPT_MAX 32
__device__ double  cuda_get_E1_local_opt (double *  shE0 ,double *  f1_x ,double *  f0_y ,double *  f0_z ,int  dir ,int  l_dir ){
	double  sum0 = 0.00000000000000000e+00 ;

	double *  ftmp ;

	if (  	(  dir == 1 )
  ){  
		(ftmp = f0_y);
(f0_y = f1_x);
(f1_x = f0_z);
(f0_z = ftmp);

	}else{
			if (  	(  dir == 2 )
  ){  
		(ftmp = f0_y);
(f0_y = f0_z);
(f0_z = f1_x);
(f1_x = ftmp);

	}else{
		0;

	 }


	 }

{
	long  xyzz ;

	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
	long  xyzy ;

	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
	long  xyzx ;

	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

(sum0 = 	(  sum0 + 	(  (shE0)[	(  	(  allidx * 3 )
 + l_dir )
] * 	(  (f1_x)[xyzx] * 	(  (f0_y)[xyzy] * (f0_z)[xyzz] )
 )
 )
 )
);
}
}}
}}
}	return  sum0 ;
}
__device__ double  cuda_get_B1_local_opt (double *  shB0 ,double *  if1_x ,double *  if1_xplus ,double *  f1_y ,double *  f0_z ,int  dir ,int  l_dir ){
	double  sum0 = 0.00000000000000000e+00 ;

	if (  	(  dir == 0 )
  ){  
		{
	long  xyzz ;

	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
	long  xyzy ;

	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
	long  xyzx ;

	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
(sum0 = 	(  sum0 + 	(  (shB0)[	(  	(  allidx * 3 )
 + l_dir )
] * 	(  	(  (if1_xplus)[xyzx] - (if1_x)[xyzx] )
 * 	(  (f1_y)[xyzy] * (f0_z)[xyzz] )
 )
 )
 )
);
}
}}
}}
}
	}else{
			if (  	(  dir == 1 )
  ){  
		{
	long  xyzz ;

	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
	long  xyzy ;

	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
	long  xyzx ;

	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  allidx ;

(allidx = 	(  xyzz + 	(  5 * 	(  xyzx + 	(  5 * xyzy )
 )
 )
 )
);
(sum0 = 	(  sum0 + 	(  (shB0)[	(  	(  allidx * 3 )
 + l_dir )
] * 	(  	(  (if1_xplus)[xyzx] - (if1_x)[xyzx] )
 * 	(  (f1_y)[xyzy] * (f0_z)[xyzz] )
 )
 )
 )
);
}
}}
}}
}
	}else{
			if (  	(  dir == 2 )
  ){  
		{
	long  xyzz ;

	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
	long  xyzy ;

	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
	long  xyzx ;

	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  allidx ;

(allidx = 	(  xyzy + 	(  5 * 	(  xyzz + 	(  5 * xyzx )
 )
 )
 )
);
(sum0 = 	(  sum0 + 	(  (shB0)[	(  	(  allidx * 3 )
 + l_dir )
] * 	(  	(  (if1_xplus)[xyzx] - (if1_x)[xyzx] )
 * 	(  (f1_y)[xyzy] * (f0_z)[xyzz] )
 )
 )
 )
);
}
}}
}}
}
	}else{
		0;

	 }


	 }


	 }

	return  sum0 ;
}
__device__ void  cuda_cal_fun_f0 (double *  outf ,double  x ,int  ix ){
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((outf)[i] = 0);
}
}((outf)[	(  0 + 	(  ix + 1 )
 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * x )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((outf)[	(  1 + 	(  ix + 1 )
 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * x )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * x )
 )
 )
 )
 )
 )
);
((outf)[	(  2 + 	(  ix + 1 )
 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * x )
 + ({
	double  tmppowvar = x ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((outf)[	(  3 + 	(  ix + 1 )
 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = x ;

	(  tmppowvar * tmppowvar )
;
}) )
);
}
__device__ void  cuda_cal_fun_f1 (double *  outf ,double  x ,int  ix ){
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((outf)[i] = 0);
}
}((outf)[	(  0 + 	(  ix + 1 )
 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * x )
 )
 )
);
((outf)[	(  1 + 	(  ix + 1 )
 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * x )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * x )
 )
 )
 )
);
((outf)[	(  2 + 	(  ix + 1 )
 )
] = 	(  5.00000000000000000e-01 * x )
);
}
__device__ void  cuda_cal_fun_if1 (double *  outf ,double  x ,int  ix ){
((outf)[0] = 1);
((outf)[1] = 1);
((outf)[3] = 0);
((outf)[4] = 0);
((outf)[	(  0 + 	(  ix + 1 )
 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * x )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((outf)[	(  1 + 	(  ix + 1 )
 )
] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = x ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * x )
 + ({
	double  tmppowvar = x ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((outf)[	(  2 + 	(  ix + 1 )
 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = x ;

	(  tmppowvar * tmppowvar )
;
}) )
);
}
__device__ void  cuda_cal_fun_df0 (double *  outf ,double  x ,int  ix ){
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((outf)[i] = 0);
}
}((outf)[	(  0 + 	(  ix + 1 )
 )
] = 	(  -5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * x )
 )
 )
);
((outf)[	(  1 + 	(  ix + 1 )
 )
] = 	(  -2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * x )
 )
 )
 )
 )
);
((outf)[	(  2 + 	(  ix + 1 )
 )
] = 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * x )
 )
 )
);
((outf)[	(  3 + 	(  ix + 1 )
 )
] = 	(  5.00000000000000000e-01 * x )
);
}
__device__ void  cuda_cal_fun_dif1 (double *  outf ,double  x ,int  ix ){
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((outf)[i] = 0);
}
}((outf)[	(  0 + 	(  ix + 1 )
 )
] = -5.00000000000000000e-01);
((outf)[	(  1 + 	(  ix + 1 )
 )
] = 0.00000000000000000e+00);
((outf)[	(  2 + 	(  ix + 1 )
 )
] = 5.00000000000000000e-01);
}

#ifdef IDX_LOCAL_XLEN
#undef IDX_LOCAL_XLEN 
#endif
#define IDX_LOCAL_XLEN 4
__global__ void  cuda_relng_1st_goto (double *  inoutput ,int *  xyzw ,double *  cu_cache ,int *  cu_xyzw ,int *  xoffset ,int *  yoffset ,int *  zoffset ,double *  fieldE ,double *  fieldB ,double *  fieldB1 ,double *  FoutJ ,long  XLEN ,long  YLEN ,long  ZLEN ,int  ovlp ,long  numvec ,int  num_ele ,long  grid_cache_len ,long  cu_cache_length ,double  DELTA_X ,double  DELTA_Y ,double  DELTA_Z ,double  Mass0 ,double  Charge0 ,double  Deltat ,double  Tori_X0 ,double  Solve_Err ){
	const long  pscmc_compute_unit_id = 	(  blockIdx.x + 	(  blockIdx.y * gridDim.x )
 )
 ;

	const long  pscmc_num_compute_units = 	(  gridDim.x * gridDim.y )
 ;

	const long  __idx = 	(  threadIdx.x + 	(  threadIdx.y * blockDim.x )
 )
 ;

	const long  __idy = 	(  blockIdx.x + 	(  blockIdx.y * gridDim.x )
 )
 ;

	const long  __xlen = 	(  blockDim.x * blockDim.y )
 ;

	const long  __ylen = 	(  gridDim.x * gridDim.y )
 ;

	const long  __global_idx = 	(  __idx + 	(  __idy * __xlen )
 )
 ;

}
