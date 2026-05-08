
#include <math.h>
#include <assert.h>
#include <stdio.h>
#define IDX_OPT_MAX 32

#define FULL_MASK 0xffffffff

#ifdef IDX_LOCAL_XLEN
#undef IDX_LOCAL_XLEN 
#endif
#define IDX_LOCAL_XLEN 32
__global__ void  cuda_nslab_midp_gc (double *  inoutput ,int *  xyzw ,double *  cu_cache ,int *  cu_xyzw ,int *  xoffset ,int *  yoffset ,int *  zoffset ,double *  fieldE ,double *  fieldB ,double *  fieldB1 ,double *  fieldE1 ,double *  FoutJ ,long  XLEN ,long  YLEN ,long  ZLEN ,int  ovlp ,long  numvec ,int  num_ele ,long  grid_cache_len ,long  cu_cache_length ,double  DELTA_X ,double  DELTA_Y ,double  DELTA_Z ,double  Mass0 ,double  Charge0 ,double  Deltat ,double  Tori_X0 ,double  r0 ,double  MIN_R0 ,double  Q0 ,double  b0 ,double  zmid ){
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

	long  numgrid = 	(  XLEN * 	(  YLEN * ZLEN )
 )
 ;

	long  numallgrid = 	(  	(  XLEN + 	(  ovlp + ovlp )
 )
 * 	(  	(  YLEN + 	(  ovlp + ovlp )
 )
 * 	(  ZLEN + 	(  ovlp + ovlp )
 )
 )
 )
 ;

	long  blk_len = 	(  numallgrid * num_ele )
 ;

	long  blk_len_x = 	(  XLEN + 	(  ovlp + ovlp )
 )
 ;

	long  blk_len_y = 	(  YLEN + 	(  ovlp + ovlp )
 )
 ;

	long  blk_len_z = 	(  ZLEN + 	(  ovlp + ovlp )
 )
 ;

	long  numgrid_cu = 	(  numgrid * numvec )
 ;

	long  grid_base_offset = 	(  __idy * 	(  numgrid * 	(  grid_cache_len * 6 )
 )
 )
 ;

	int  cu_load = (cu_xyzw)[	(  4 * __idy )
] ;

	int  call_sort = 1 ;

	int  cr_allgid = 0 ;

	int  use_local_particle_position = 1 ;

	int  mdx ;

	int  mdy ;

	int  mdz ;

	__shared__ double   shE0  [375];
	__shared__ double   shB0  [375];
	__shared__ double   shB1  [375];
	__shared__ double   shE1  [375];
{
	long  l1 ;

	for ((l1 = 0) ; 	(  l1 < cu_load )
 ; (l1 = 	(  l1 + 1 )
))
	{
	long  load0 = 1 ;

	long  new_load = load0 ;

	const long  global_idy_tmp = __idy ;

(use_local_particle_position = 1);
	if (  load0  ){  
			double  TX0 = Tori_X0 ;

	long  i_idy = __idy ;

	double  XO = (xoffset)[i_idy] ;

	double  YO = (yoffset)[i_idy] ;

	double  ZO = (zoffset)[i_idy] ;

	double  Midx = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[0] )
):(mdx)) ;

	double  Midy = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[1] )
):(mdy)) ;

	double  Midz = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[2] )
):(mdz)) ;

	if (  	(  Midx < 0 )
  ){  
		(Midx = 0);

	}else{
		0;

	 }

	if (  	(  Midy < 0 )
  ){  
		(Midy = 0);

	}else{
		0;

	 }

	if (  	(  Midz < 0 )
  ){  
		(Midz = 0);

	}else{
		0;

	 }

	if (  	(  Midx > 	(  XLEN - 1 )
 )
  ){  
		(Midx = 	(  XLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midy > 	(  YLEN - 1 )
 )
  ){  
		(Midy = 	(  YLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midz > 	(  ZLEN - 1 )
 )
  ){  
		(Midz = 	(  ZLEN - 1 )
);

	}else{
		0;

	 }

	int  iMidx = Midx ;

	int  iMidy = Midy ;

	int  iMidz = Midz ;

	int  Bidx = 	(  Midx - 1 )
 ;

	int  Bidy = 	(  Midy - 1 )
 ;

	int  Bidz = 	(  Midz - 1 )
 ;

	int  bBidx = 	(  Midx - 2 )
 ;

	int  bBidy = 	(  Midy - 2 )
 ;

	int  bBidz = 	(  Midz - 2 )
 ;

	double  QE_MASS = 	(  Charge0 / Mass0 )
 ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  MYGEN1105 = 0 ;

	for (0 ; 	(  MYGEN1105 < 	(  3 * 5 )
 )
 ; (MYGEN1105 = 	(  MYGEN1105 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1105 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE1 + total_idx )
)[ridx] = (	(  fieldE1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1107 = 0 ;

	for (0 ; 	(  MYGEN1107 < 	(  3 * 5 )
 )
 ; (MYGEN1107 = 	(  MYGEN1107 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1107 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE0 + total_idx )
)[ridx] = (	(  fieldE + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1109 = 0 ;

	for (0 ; 	(  MYGEN1109 < 	(  3 * 5 )
 )
 ; (MYGEN1109 = 	(  MYGEN1109 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1109 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB0 + total_idx )
)[ridx] = (	(  fieldB + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1111 = 0 ;

	for (0 ; 	(  MYGEN1111 < 	(  3 * 5 )
 )
 ; (MYGEN1111 = 	(  MYGEN1111 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1111 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB1 + total_idx )
)[ridx] = (	(  fieldB1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;
{
	int  g_inner ;

	for ((g_inner = 0) ; 	(  g_inner < load0 )
 ; (g_inner = 	(  g_inner + __xlen )
))
	{
	double  simd_mask = 1 ;

	int  g = 	(  g_inner + __idx )
 ;

	int  _gen_long_for_opt_loop_already_idx_0 = 	(  g >= load0 )
 ;

	double   local_particle_head  [6];
{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

((local_particle_head)[stmpg1] = ((	(  cid < load0 )
)?((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
]):((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  g_inner * 6 )
 )
])));
}
}	double  xx1 = (local_particle_head)[0] ;

	double  xy1 = (local_particle_head)[1] ;

	double  xz1 = (local_particle_head)[2] ;

	double  vx0 = (local_particle_head)[3] ;

	double  vy0 = (local_particle_head)[4] ;

	double  vz0 = (local_particle_head)[5] ;

(xx1 = 	(  xx1 + -5.00000000000000000e-01 )
);
(xy1 = 	(  xy1 + -5.00000000000000000e-01 )
);
(xz1 = 	(  xz1 + -5.00000000000000000e-01 )
);
	double  rx = 	(  xx1 - Midx )
 ;

	double  ry = 	(  xy1 - Midy )
 ;

	double  rz = 	(  xz1 - Midz )
 ;

	double  xx0 = 	(  xx1 - 	(  Deltat * vx0 )
 )
 ;

	double  xy0 = 	(  xy1 - 	(  Deltat * vy0 )
 )
 ;

	double  xz0 = 	(  xz1 - 	(  Deltat * vz0 )
 )
 ;

	double  Midx0 = 	floor ( xx0 )
 ;

	double  Midx1 = 	floor ( xx1 )
 ;

	double  Midy0 = 	floor ( xy0 )
 ;

	double  Midy1 = 	floor ( xy1 )
 ;

	double  Midz0 = 	floor ( xz0 )
 ;

	double  Midz1 = 	floor ( xz1 )
 ;

	double  rx0 = 	(  xx0 - Midx0 )
 ;

	double  rx1 = 	(  xx1 - Midx1 )
 ;

	double  ry0 = 	(  xy0 - Midy0 )
 ;

	double  ry1 = 	(  xy1 - Midy1 )
 ;

	double  rz0 = 	(  xz0 - Midz0 )
 ;

	double  rz1 = 	(  xz1 - Midz1 )
 ;

	double  dixx0 = 	(  Midx0 - Midx )
 ;

	double  dixx1 = 	(  Midx1 - Midx )
 ;

	double  dixy0 = 	(  Midy0 - Midy )
 ;

	double  dixy1 = 	(  Midy1 - Midy )
 ;

	double  dixz0 = 	(  Midz0 - Midz )
 ;

	double  dixz1 = 	(  Midz1 - Midz )
 ;

	double   f0_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x0)[i] = 0);
}
}((f0_x0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[0] = 	(  	(  (f0_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 )
);
((f0_x0)[1] = 	(  	(  (f0_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x0)[2] = 	(  	(  (f0_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[3] = 	(  	(  (f0_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[4] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  (f0_x0)[4] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x0)[i] = 0);
}
}((f1_x0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
);
((f1_x0)[0] = 	(  	(  (f1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
);
((f1_x0)[1] = 	(  	(  (f1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  5.00000000000000000e-01 * rx0 )
);
((f1_x0)[2] = 	(  	(  (f1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  (f1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   if1_x0  [5];
((if1_x0)[0] = 1);
((if1_x0)[1] = 1);
((if1_x0)[3] = 0);
((if1_x0)[4] = 0);
((if1_x0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x0)[0] = 	(  	(  (if1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x0)[1] = 	(  	(  (if1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x0)[2] = 	(  	(  (if1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  (if1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f0_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y0)[i] = 0);
}
}((f0_y0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[0] = 	(  	(  (f0_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 )
);
((f0_y0)[1] = 	(  	(  (f0_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y0)[2] = 	(  	(  (f0_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[3] = 	(  	(  (f0_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[4] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  (f0_y0)[4] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y0)[i] = 0);
}
}((f1_y0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
);
((f1_y0)[0] = 	(  	(  (f1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
);
((f1_y0)[1] = 	(  	(  (f1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  5.00000000000000000e-01 * ry0 )
);
((f1_y0)[2] = 	(  	(  (f1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  (f1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   if1_y0  [5];
((if1_y0)[0] = 1);
((if1_y0)[1] = 1);
((if1_y0)[3] = 0);
((if1_y0)[4] = 0);
((if1_y0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y0)[0] = 	(  	(  (if1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y0)[1] = 	(  	(  (if1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y0)[2] = 	(  	(  (if1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  (if1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f0_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z0)[i] = 0);
}
}((f0_z0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[0] = 	(  	(  (f0_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 )
);
((f0_z0)[1] = 	(  	(  (f0_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z0)[2] = 	(  	(  (f0_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[3] = 	(  	(  (f0_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[4] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  (f0_z0)[4] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z0)[i] = 0);
}
}((f1_z0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
);
((f1_z0)[0] = 	(  	(  (f1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
);
((f1_z0)[1] = 	(  	(  (f1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  5.00000000000000000e-01 * rz0 )
);
((f1_z0)[2] = 	(  	(  (f1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  (f1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   if1_z0  [5];
((if1_z0)[0] = 1);
((if1_z0)[1] = 1);
((if1_z0)[3] = 0);
((if1_z0)[4] = 0);
((if1_z0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z0)[0] = 	(  	(  (if1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z0)[1] = 	(  	(  (if1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z0)[2] = 	(  	(  (if1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  (if1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f0_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x1)[i] = 0);
}
}((f0_x1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[0] = 	(  	(  (f0_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 )
);
((f0_x1)[1] = 	(  	(  (f0_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x1)[2] = 	(  	(  (f0_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[3] = 	(  	(  (f0_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[4] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  (f0_x1)[4] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x1)[i] = 0);
}
}((f1_x1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((f1_x1)[0] = 	(  	(  (f1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((f1_x1)[1] = 	(  	(  (f1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  5.00000000000000000e-01 * rx1 )
);
((f1_x1)[2] = 	(  	(  (f1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  (f1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   if1_x1  [5];
((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_x1)[3] = 0);
((if1_x1)[4] = 0);
((if1_x1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x1)[0] = 	(  	(  (if1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x1)[1] = 	(  	(  (if1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x1)[2] = 	(  	(  (if1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  (if1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f0_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y1)[i] = 0);
}
}((f0_y1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[0] = 	(  	(  (f0_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 )
);
((f0_y1)[1] = 	(  	(  (f0_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y1)[2] = 	(  	(  (f0_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[3] = 	(  	(  (f0_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[4] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  (f0_y1)[4] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y1)[i] = 0);
}
}((f1_y1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((f1_y1)[0] = 	(  	(  (f1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((f1_y1)[1] = 	(  	(  (f1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  5.00000000000000000e-01 * ry1 )
);
((f1_y1)[2] = 	(  	(  (f1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  (f1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   if1_y1  [5];
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_y1)[3] = 0);
((if1_y1)[4] = 0);
((if1_y1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y1)[0] = 	(  	(  (if1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y1)[1] = 	(  	(  (if1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y1)[2] = 	(  	(  (if1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  (if1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f0_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z1)[i] = 0);
}
}((f0_z1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[0] = 	(  	(  (f0_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 )
);
((f0_z1)[1] = 	(  	(  (f0_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z1)[2] = 	(  	(  (f0_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[3] = 	(  	(  (f0_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[4] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  (f0_z1)[4] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   f1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z1)[i] = 0);
}
}((f1_z1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((f1_z1)[0] = 	(  	(  (f1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((f1_z1)[1] = 	(  	(  (f1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  5.00000000000000000e-01 * rz1 )
);
((f1_z1)[2] = 	(  	(  (f1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  (f1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   if1_z1  [5];
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((if1_z1)[3] = 0);
((if1_z1)[4] = 0);
((if1_z1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z1)[0] = 	(  	(  (if1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z1)[1] = 	(  	(  (if1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z1)[2] = 	(  	(  (if1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  (if1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double  AllEx = 0 ;

	double  AllEy = 0 ;

	double  AllEz = 0 ;

{
	long  idz ;

	for ((idz = 0) ; 	(  idz < 5 )
 ; (idz = 	(  idz + 1 )
))
	{
{
	long  idy ;

	for ((idy = 0) ; 	(  idy < 5 )
 ; (idy = 	(  idy + 1 )
))
	{
{
	long  idx ;

	for ((idx = 0) ; 	(  idx < 4 )
 ; (idx = 	(  idx + 1 )
))
	{
(AllEx = 	(  AllEx + 	(  	(  (shE0)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_x1)[idx] * 	(  (f0_y1)[idy] * (f0_z1)[idz] )
 )
 )
 )
);
(AllEy = 	(  AllEy + 	(  	(  (shE0)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_y1)[idx] * 	(  (f0_z1)[idy] * (f0_x1)[idz] )
 )
 )
 )
);
(AllEz = 	(  AllEz + 	(  	(  (shE0)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_z1)[idx] * 	(  (f0_x1)[idy] * (f0_y1)[idz] )
 )
 )
 )
);
}
}}
}}
}	double  allincfvx ;

	double  allincfvy ;

	double  allincfvz ;

(allincfvx = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEx )
 )
);
(allincfvy = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEy )
 )
);
(allincfvz = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEz )
 )
);
	double  DT = Deltat ;

{
	double  newvx = vx0 ;

	double  newvy = vy0 ;

	double  newvz = vz0 ;

	double  curB0 = (shB0)[2] ;

	double  dxdt = 	(  allincfvy / curB0 )
 ;

	double  dydt = 	(  	(  -1 * allincfvx )
 / curB0 )
 ;

	double  newxx = 	(  dxdt + xx1 )
 ;

	double  newxy = 	(  dydt + xy1 )
 ;

	double  newxz = xz1 ;

(newxx = 	(  newxx + 5.00000000000000000e-01 )
);
(newxy = 	(  newxy + 5.00000000000000000e-01 )
);
(newxz = 	(  newxz + 5.00000000000000000e-01 )
);
((local_particle_head)[0] = newxx);
((local_particle_head)[1] = newxy);
((local_particle_head)[2] = newxz);
((local_particle_head)[3] = newvx);
((local_particle_head)[4] = newvy);
((local_particle_head)[5] = newvz);
}{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

	if (  	(  cid < load0 )
  ){  
		((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
] = (local_particle_head)[stmpg1]);

	}else{
		0;

	 }

}
}}
0;
}	__syncthreads (  )
;

	}else{
		0;

	 }

}
}{
	long  allgid ;

	for ((allgid = 0) ; 	(  allgid < numgrid )
 ; (allgid = 	(  allgid + 1 )
))
	{
	int  new_load_tmp = (xyzw)[	(  4 * 	(  	(  __idy * numgrid )
 + allgid )
 )
] ;

	long  c_gid = allgid ;

(cr_allgid = allgid);
(use_local_particle_position = 0);
(mdx = 	(  c_gid % XLEN )
);
(mdy = 	(  	(  c_gid / XLEN )
 % YLEN )
);
(mdz = 	(  c_gid / 	(  XLEN * YLEN )
 )
);
	int  load0 = new_load_tmp ;

	int  new_load = new_load_tmp ;

	const long  global_idy_tmp = __idy ;

	if (  load0  ){  
			double  TX0 = Tori_X0 ;

	long  i_idy = __idy ;

	double  XO = (xoffset)[i_idy] ;

	double  YO = (yoffset)[i_idy] ;

	double  ZO = (zoffset)[i_idy] ;

	double  Midx = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[0] )
):(mdx)) ;

	double  Midy = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[1] )
):(mdy)) ;

	double  Midz = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[2] )
):(mdz)) ;

	if (  	(  Midx < 0 )
  ){  
		(Midx = 0);

	}else{
		0;

	 }

	if (  	(  Midy < 0 )
  ){  
		(Midy = 0);

	}else{
		0;

	 }

	if (  	(  Midz < 0 )
  ){  
		(Midz = 0);

	}else{
		0;

	 }

	if (  	(  Midx > 	(  XLEN - 1 )
 )
  ){  
		(Midx = 	(  XLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midy > 	(  YLEN - 1 )
 )
  ){  
		(Midy = 	(  YLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midz > 	(  ZLEN - 1 )
 )
  ){  
		(Midz = 	(  ZLEN - 1 )
);

	}else{
		0;

	 }

	int  iMidx = Midx ;

	int  iMidy = Midy ;

	int  iMidz = Midz ;

	int  Bidx = 	(  Midx - 1 )
 ;

	int  Bidy = 	(  Midy - 1 )
 ;

	int  Bidz = 	(  Midz - 1 )
 ;

	int  bBidx = 	(  Midx - 2 )
 ;

	int  bBidy = 	(  Midy - 2 )
 ;

	int  bBidz = 	(  Midz - 2 )
 ;

	double  QE_MASS = 	(  Charge0 / Mass0 )
 ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  MYGEN1113 = 0 ;

	for (0 ; 	(  MYGEN1113 < 	(  3 * 5 )
 )
 ; (MYGEN1113 = 	(  MYGEN1113 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1113 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE1 + total_idx )
)[ridx] = (	(  fieldE1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1115 = 0 ;

	for (0 ; 	(  MYGEN1115 < 	(  3 * 5 )
 )
 ; (MYGEN1115 = 	(  MYGEN1115 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1115 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE0 + total_idx )
)[ridx] = (	(  fieldE + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1117 = 0 ;

	for (0 ; 	(  MYGEN1117 < 	(  3 * 5 )
 )
 ; (MYGEN1117 = 	(  MYGEN1117 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1117 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB0 + total_idx )
)[ridx] = (	(  fieldB + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1119 = 0 ;

	for (0 ; 	(  MYGEN1119 < 	(  3 * 5 )
 )
 ; (MYGEN1119 = 	(  MYGEN1119 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1119 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB1 + total_idx )
)[ridx] = (	(  fieldB1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;
{
	int  g_inner ;

	for ((g_inner = 0) ; 	(  g_inner < load0 )
 ; (g_inner = 	(  g_inner + __xlen )
))
	{
	double  simd_mask = 1 ;

	int  g = 	(  g_inner + __idx )
 ;

	int  _gen_long_for_opt_loop_already_idx_0 = 	(  g >= load0 )
 ;

	double   local_particle_head  [6];
{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

((local_particle_head)[stmpg1] = ((	(  cid < load0 )
)?((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
]):((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  g_inner * 6 )
 )
])));
}
}	double  xx1 = (local_particle_head)[0] ;

	double  xy1 = (local_particle_head)[1] ;

	double  xz1 = (local_particle_head)[2] ;

	double  vx0 = (local_particle_head)[3] ;

	double  vy0 = (local_particle_head)[4] ;

	double  vz0 = (local_particle_head)[5] ;

(xx1 = 	(  xx1 + -5.00000000000000000e-01 )
);
(xy1 = 	(  xy1 + -5.00000000000000000e-01 )
);
(xz1 = 	(  xz1 + -5.00000000000000000e-01 )
);
	double  rx = 	(  xx1 - Midx )
 ;

	double  ry = 	(  xy1 - Midy )
 ;

	double  rz = 	(  xz1 - Midz )
 ;

	double  xx0 = 	(  xx1 - 	(  Deltat * vx0 )
 )
 ;

	double  xy0 = 	(  xy1 - 	(  Deltat * vy0 )
 )
 ;

	double  xz0 = 	(  xz1 - 	(  Deltat * vz0 )
 )
 ;

	double  Midx0 = 	floor ( xx0 )
 ;

	double  Midx1 = 	floor ( xx1 )
 ;

	double  Midy0 = 	floor ( xy0 )
 ;

	double  Midy1 = 	floor ( xy1 )
 ;

	double  Midz0 = 	floor ( xz0 )
 ;

	double  Midz1 = 	floor ( xz1 )
 ;

	double  rx0 = 	(  xx0 - Midx0 )
 ;

	double  rx1 = 	(  xx1 - Midx1 )
 ;

	double  ry0 = 	(  xy0 - Midy0 )
 ;

	double  ry1 = 	(  xy1 - Midy1 )
 ;

	double  rz0 = 	(  xz0 - Midz0 )
 ;

	double  rz1 = 	(  xz1 - Midz1 )
 ;

	double  dixx0 = 	(  Midx0 - Midx )
 ;

	double  dixx1 = 	(  Midx1 - Midx )
 ;

	double  dixy0 = 	(  Midy0 - Midy )
 ;

	double  dixy1 = 	(  Midy1 - Midy )
 ;

	double  dixz0 = 	(  Midz0 - Midz )
 ;

	double  dixz1 = 	(  Midz1 - Midz )
 ;

	double   f0_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x0)[i] = 0);
}
}((f0_x0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[0] = 	(  	(  (f0_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 )
);
((f0_x0)[1] = 	(  	(  (f0_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x0)[2] = 	(  	(  (f0_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[3] = 	(  	(  (f0_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[4] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  (f0_x0)[4] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x0)[i] = 0);
}
}((f1_x0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
);
((f1_x0)[0] = 	(  	(  (f1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
);
((f1_x0)[1] = 	(  	(  (f1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  5.00000000000000000e-01 * rx0 )
);
((f1_x0)[2] = 	(  	(  (f1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  (f1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   if1_x0  [5];
((if1_x0)[0] = 1);
((if1_x0)[1] = 1);
((if1_x0)[3] = 0);
((if1_x0)[4] = 0);
((if1_x0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x0)[0] = 	(  	(  (if1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x0)[1] = 	(  	(  (if1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x0)[2] = 	(  	(  (if1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  (if1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f0_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y0)[i] = 0);
}
}((f0_y0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[0] = 	(  	(  (f0_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 )
);
((f0_y0)[1] = 	(  	(  (f0_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y0)[2] = 	(  	(  (f0_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[3] = 	(  	(  (f0_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[4] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  (f0_y0)[4] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y0)[i] = 0);
}
}((f1_y0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
);
((f1_y0)[0] = 	(  	(  (f1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
);
((f1_y0)[1] = 	(  	(  (f1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  5.00000000000000000e-01 * ry0 )
);
((f1_y0)[2] = 	(  	(  (f1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  (f1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   if1_y0  [5];
((if1_y0)[0] = 1);
((if1_y0)[1] = 1);
((if1_y0)[3] = 0);
((if1_y0)[4] = 0);
((if1_y0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y0)[0] = 	(  	(  (if1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y0)[1] = 	(  	(  (if1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y0)[2] = 	(  	(  (if1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  (if1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f0_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z0)[i] = 0);
}
}((f0_z0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[0] = 	(  	(  (f0_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 )
);
((f0_z0)[1] = 	(  	(  (f0_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z0)[2] = 	(  	(  (f0_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[3] = 	(  	(  (f0_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[4] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  (f0_z0)[4] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z0)[i] = 0);
}
}((f1_z0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
);
((f1_z0)[0] = 	(  	(  (f1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
);
((f1_z0)[1] = 	(  	(  (f1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  5.00000000000000000e-01 * rz0 )
);
((f1_z0)[2] = 	(  	(  (f1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  (f1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   if1_z0  [5];
((if1_z0)[0] = 1);
((if1_z0)[1] = 1);
((if1_z0)[3] = 0);
((if1_z0)[4] = 0);
((if1_z0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z0)[0] = 	(  	(  (if1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z0)[1] = 	(  	(  (if1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z0)[2] = 	(  	(  (if1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  (if1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f0_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x1)[i] = 0);
}
}((f0_x1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[0] = 	(  	(  (f0_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 )
);
((f0_x1)[1] = 	(  	(  (f0_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x1)[2] = 	(  	(  (f0_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[3] = 	(  	(  (f0_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[4] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  (f0_x1)[4] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x1)[i] = 0);
}
}((f1_x1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((f1_x1)[0] = 	(  	(  (f1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((f1_x1)[1] = 	(  	(  (f1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  5.00000000000000000e-01 * rx1 )
);
((f1_x1)[2] = 	(  	(  (f1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  (f1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   if1_x1  [5];
((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_x1)[3] = 0);
((if1_x1)[4] = 0);
((if1_x1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x1)[0] = 	(  	(  (if1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x1)[1] = 	(  	(  (if1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x1)[2] = 	(  	(  (if1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  (if1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f0_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y1)[i] = 0);
}
}((f0_y1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[0] = 	(  	(  (f0_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 )
);
((f0_y1)[1] = 	(  	(  (f0_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y1)[2] = 	(  	(  (f0_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[3] = 	(  	(  (f0_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[4] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  (f0_y1)[4] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y1)[i] = 0);
}
}((f1_y1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((f1_y1)[0] = 	(  	(  (f1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((f1_y1)[1] = 	(  	(  (f1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  5.00000000000000000e-01 * ry1 )
);
((f1_y1)[2] = 	(  	(  (f1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  (f1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   if1_y1  [5];
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_y1)[3] = 0);
((if1_y1)[4] = 0);
((if1_y1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y1)[0] = 	(  	(  (if1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y1)[1] = 	(  	(  (if1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y1)[2] = 	(  	(  (if1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  (if1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f0_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z1)[i] = 0);
}
}((f0_z1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[0] = 	(  	(  (f0_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 )
);
((f0_z1)[1] = 	(  	(  (f0_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z1)[2] = 	(  	(  (f0_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[3] = 	(  	(  (f0_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[4] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  (f0_z1)[4] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   f1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z1)[i] = 0);
}
}((f1_z1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((f1_z1)[0] = 	(  	(  (f1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((f1_z1)[1] = 	(  	(  (f1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  5.00000000000000000e-01 * rz1 )
);
((f1_z1)[2] = 	(  	(  (f1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  (f1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   if1_z1  [5];
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((if1_z1)[3] = 0);
((if1_z1)[4] = 0);
((if1_z1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z1)[0] = 	(  	(  (if1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z1)[1] = 	(  	(  (if1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z1)[2] = 	(  	(  (if1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  (if1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double  AllEx = 0 ;

	double  AllEy = 0 ;

	double  AllEz = 0 ;

{
	long  idz ;

	for ((idz = 0) ; 	(  idz < 5 )
 ; (idz = 	(  idz + 1 )
))
	{
{
	long  idy ;

	for ((idy = 0) ; 	(  idy < 5 )
 ; (idy = 	(  idy + 1 )
))
	{
{
	long  idx ;

	for ((idx = 0) ; 	(  idx < 4 )
 ; (idx = 	(  idx + 1 )
))
	{
(AllEx = 	(  AllEx + 	(  	(  (shE0)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_x1)[idx] * 	(  (f0_y1)[idy] * (f0_z1)[idz] )
 )
 )
 )
);
(AllEy = 	(  AllEy + 	(  	(  (shE0)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_y1)[idx] * 	(  (f0_z1)[idy] * (f0_x1)[idz] )
 )
 )
 )
);
(AllEz = 	(  AllEz + 	(  	(  (shE0)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_z1)[idx] * 	(  (f0_x1)[idy] * (f0_y1)[idz] )
 )
 )
 )
);
}
}}
}}
}	double  allincfvx ;

	double  allincfvy ;

	double  allincfvz ;

(allincfvx = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEx )
 )
);
(allincfvy = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEy )
 )
);
(allincfvz = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEz )
 )
);
	double  DT = Deltat ;

{
	double  newvx = vx0 ;

	double  newvy = vy0 ;

	double  newvz = vz0 ;

	double  curB0 = (shB0)[2] ;

	double  dxdt = 	(  allincfvy / curB0 )
 ;

	double  dydt = 	(  	(  -1 * allincfvx )
 / curB0 )
 ;

	double  newxx = 	(  dxdt + xx1 )
 ;

	double  newxy = 	(  dydt + xy1 )
 ;

	double  newxz = xz1 ;

(newxx = 	(  newxx + 5.00000000000000000e-01 )
);
(newxy = 	(  newxy + 5.00000000000000000e-01 )
);
(newxz = 	(  newxz + 5.00000000000000000e-01 )
);
((local_particle_head)[0] = newxx);
((local_particle_head)[1] = newxy);
((local_particle_head)[2] = newxz);
((local_particle_head)[3] = newvx);
((local_particle_head)[4] = newvy);
((local_particle_head)[5] = newvz);
}{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

	if (  	(  cid < load0 )
  ){  
		((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
] = (local_particle_head)[stmpg1]);

	}else{
		0;

	 }

}
}}
0;
}	__syncthreads (  )
;

	}else{
		0;

	 }

	if (  	(  load0 != new_load )
  ){  
		((xyzw)[	(  4 * 	(  	(  __idy * numgrid )
 + allgid )
 )
] = new_load);

	}else{
		0;

	 }

}
}}

#ifdef IDX_LOCAL_XLEN
#undef IDX_LOCAL_XLEN 
#endif
#define IDX_LOCAL_XLEN 32
__global__ void  cuda_slab_midp_nr (double *  inoutput ,int *  xyzw ,double *  cu_cache ,int *  cu_xyzw ,int *  xoffset ,int *  yoffset ,int *  zoffset ,double *  fieldE ,double *  fieldB ,double *  fieldB1 ,double *  fieldE1 ,double *  FoutJ ,long  XLEN ,long  YLEN ,long  ZLEN ,int  ovlp ,long  numvec ,int  num_ele ,long  grid_cache_len ,long  cu_cache_length ,double  DELTA_X ,double  DELTA_Y ,double  DELTA_Z ,double  Mass0 ,double  Charge0 ,double  Deltat ,double  Tori_X0 ,double  r0 ,double  MIN_R0 ,double  Q0 ,double  b0 ,double  zmid ){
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

	long  numgrid = 	(  XLEN * 	(  YLEN * ZLEN )
 )
 ;

	long  numallgrid = 	(  	(  XLEN + 	(  ovlp + ovlp )
 )
 * 	(  	(  YLEN + 	(  ovlp + ovlp )
 )
 * 	(  ZLEN + 	(  ovlp + ovlp )
 )
 )
 )
 ;

	long  blk_len = 	(  numallgrid * num_ele )
 ;

	long  blk_len_x = 	(  XLEN + 	(  ovlp + ovlp )
 )
 ;

	long  blk_len_y = 	(  YLEN + 	(  ovlp + ovlp )
 )
 ;

	long  blk_len_z = 	(  ZLEN + 	(  ovlp + ovlp )
 )
 ;

	long  numgrid_cu = 	(  numgrid * numvec )
 ;

	long  grid_base_offset = 	(  __idy * 	(  numgrid * 	(  grid_cache_len * 6 )
 )
 )
 ;

	int  cu_load = (cu_xyzw)[	(  4 * __idy )
] ;

	int  call_sort = 1 ;

	int  cr_allgid = 0 ;

	int  use_local_particle_position = 1 ;

	int  mdx ;

	int  mdy ;

	int  mdz ;

	__shared__ double   shE0  [192];
	__shared__ double   shE1  [192];
{
	long  l1 ;

	for ((l1 = 0) ; 	(  l1 < cu_load )
 ; (l1 = 	(  l1 + 1 )
))
	{
	long  load0 = 1 ;

	long  new_load = load0 ;

	const long  global_idy_tmp = __idy ;

(use_local_particle_position = 1);
	if (  load0  ){  
			double  TX0 = Tori_X0 ;

	long  i_idy = __idy ;

	double  XO = (xoffset)[i_idy] ;

	double  YO = (yoffset)[i_idy] ;

	double  ZO = (zoffset)[i_idy] ;

	double  Midx = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[0] )
):(mdx)) ;

	double  Midy = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[1] )
):(mdy)) ;

	double  Midz = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[2] )
):(mdz)) ;

	if (  	(  Midx < 0 )
  ){  
		(Midx = 0);

	}else{
		0;

	 }

	if (  	(  Midy < 0 )
  ){  
		(Midy = 0);

	}else{
		0;

	 }

	if (  	(  Midz < 0 )
  ){  
		(Midz = 0);

	}else{
		0;

	 }

	if (  	(  Midx > 	(  XLEN - 1 )
 )
  ){  
		(Midx = 	(  XLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midy > 	(  YLEN - 1 )
 )
  ){  
		(Midy = 	(  YLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midz > 	(  ZLEN - 1 )
 )
  ){  
		(Midz = 	(  ZLEN - 1 )
);

	}else{
		0;

	 }

	int  iMidx = Midx ;

	int  iMidy = Midy ;

	int  iMidz = Midz ;

	int  Bidx = 	(  Midx - 1 )
 ;

	int  Bidy = 	(  Midy - 1 )
 ;

	int  Bidz = 	(  Midz - 1 )
 ;

	int  bBidx = 	(  Midx - 2 )
 ;

	int  bBidy = 	(  Midy - 2 )
 ;

	int  bBidz = 	(  Midz - 2 )
 ;

	double  QE_MASS = 	(  Charge0 / Mass0 )
 ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

{
	long  xyzz ;

	for ((xyzz = 0) ; 	(  xyzz < 4 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
	long  xyzy ;

	for ((xyzy = 0) ; 	(  xyzy < 4 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
	long  xyzx ;

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  4 * 	(  xyzy + 	(  4 * xyzz )
 )
 )
 )
 ;

{
	long  MYGEN1121 = 0 ;

	for (0 ; 	(  MYGEN1121 < 	(  3 * 4 )
 )
 ; (MYGEN1121 = 	(  MYGEN1121 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1121 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 4 )
 )
  ){  
		((	(  shE0 + total_idx )
)[ridx] = (	(  fieldE + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  Bidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + Bidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + Bidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1123 = 0 ;

	for (0 ; 	(  MYGEN1123 < 	(  3 * 4 )
 )
 ; (MYGEN1123 = 	(  MYGEN1123 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1123 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 4 )
 )
  ){  
		((	(  shE1 + total_idx )
)[ridx] = (	(  fieldE1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  Bidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + Bidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + Bidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}{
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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

}
}}
}}
}	__syncthreads (  )
;
{
	int  g_inner ;

	for ((g_inner = 0) ; 	(  g_inner < load0 )
 ; (g_inner = 	(  g_inner + __xlen )
))
	{
	double  simd_mask = 1 ;

	int  g = 	(  g_inner + __idx )
 ;

	int  _gen_long_for_opt_loop_already_idx_0 = 	(  g >= load0 )
 ;

	double   local_particle_head  [6];
{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

((local_particle_head)[stmpg1] = ((	(  cid < load0 )
)?((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
]):((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  g_inner * 6 )
 )
])));
}
}	double  xx1 = (local_particle_head)[0] ;

	double  xy1 = (local_particle_head)[1] ;

	double  xz1 = (local_particle_head)[2] ;

	double  vx0 = (local_particle_head)[3] ;

	double  vy0 = (local_particle_head)[4] ;

	double  vz0 = (local_particle_head)[5] ;

	double  rx = 	(  xx1 - Midx )
 ;

	double  ry = 	(  xy1 - Midy )
 ;

	double  rz = 	(  xz1 - Midz )
 ;

	double  xx0 = 	(  xx1 - 	(  Deltat * vx0 )
 )
 ;

	double  xy0 = 	(  xy1 - 	(  Deltat * vy0 )
 )
 ;

	double  xz0 = 	(  xz1 - 	(  Deltat * vz0 )
 )
 ;

	double   fEx  [4];
	double   fEy  [4];
	double   fEz  [4];
	double   fdEx  [3];
	double   fdEy  [3];
	double   fdEz  [3];
	double  AllEx = 0 ;

	double  AllEy = 0 ;

	double  AllEz = 0 ;

((fEx)[0] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEy)[0] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEz)[0] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEx)[1] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 )
 )
 )
 )
);
((fEy)[1] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 )
 )
 )
 )
);
((fEz)[1] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 )
 )
 )
 )
);
((fEx)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx )
 + ({
	double  tmppowvar = rx ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((fEy)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry )
 + ({
	double  tmppowvar = ry ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((fEz)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz )
 + ({
	double  tmppowvar = rz ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((fEx)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEy)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEz)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fdEx)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 )
);
((fdEy)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 )
);
((fdEz)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 )
);
((fdEx)[1] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 )
 )
);
((fdEy)[1] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 )
 )
);
((fdEz)[1] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 )
 )
);
((fdEx)[2] = 	(  5.00000000000000000e-01 * rx )
);
((fdEy)[2] = 	(  5.00000000000000000e-01 * ry )
);
((fdEz)[2] = 	(  5.00000000000000000e-01 * rz )
);
{
	long  idz ;

	for ((idz = 0) ; 	(  idz < 4 )
 ; (idz = 	(  idz + 1 )
))
	{
{
	long  idy ;

	for ((idy = 0) ; 	(  idy < 4 )
 ; (idy = 	(  idy + 1 )
))
	{
{
	long  idx ;

	for ((idx = 0) ; 	(  idx < 3 )
 ; (idx = 	(  idx + 1 )
))
	{
(AllEx = 	(  AllEx + 	(  (shE0)[	(  0 + 	(  3 * 	(  idx + 	(  4 * 	(  idy + 	(  idz * 4 )
 )
 )
 )
 )
 )
] * 	(  (fdEx)[idx] * 	(  (fEy)[idy] * (fEz)[idz] )
 )
 )
 )
);
(AllEy = 	(  AllEy + 	(  (shE0)[	(  1 + 	(  3 * 	(  idz + 	(  4 * 	(  idx + 	(  idy * 4 )
 )
 )
 )
 )
 )
] * 	(  (fdEy)[idx] * 	(  (fEz)[idy] * (fEx)[idz] )
 )
 )
 )
);
(AllEz = 	(  AllEz + 	(  (shE0)[	(  2 + 	(  3 * 	(  idy + 	(  4 * 	(  idz + 	(  idx * 4 )
 )
 )
 )
 )
 )
] * 	(  (fdEz)[idx] * 	(  (fEx)[idy] * (fEy)[idz] )
 )
 )
 )
);
}
}}
}}
}(AllEx = 0);
(AllEy = 0);
(AllEz = 0);
	double  allincfvx ;

	double  allincfvy ;

	double  allincfvz ;

(allincfvx = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEx )
 )
);
(allincfvy = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEy )
 )
);
(allincfvz = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEz )
 )
);
	double  DT = Deltat ;

{
	double  x0 ;

(x0 = 	(  xx0 + XO )
);
	double  y0 = 	(  xy0 + YO )
 ;

	double  z0 = 	(  	(  xz0 + ZO )
 - zmid )
 ;

	double  x1 = 	(  xx1 + XO )
 ;

	double  y1 = 	(  xy1 + YO )
 ;

	double  z1 = 	(  	(  xz1 + ZO )
 - zmid )
 ;

	double  mzero = 0.00000000000000000e+00 ;

	double  iBx = 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  	(  	(  b0 * 	(  r0 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  TX0 + x1 )
 ;

tmppowvar;
}) )
 * z1 )
 )
 )
 - 	(  b0 * 	(  r0 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  TX0 + x1 )
 ;

tmppowvar;
}) )
 * z0 )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  y1 * 	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  	(  	(  1.20000000000000000e+01 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -2.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * TX0 )
 + 	(  	(  -1.20000000000000000e+01 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -1.20000000000000000e+01 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * x1 )
 + 	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  4.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  1.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  8.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  -2.40000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -2.40000000000000000e+01 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  4.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  1.60000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 + 	(  1.20000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  4.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  -2.40000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -2.40000000000000000e+01 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  7.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.40000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  3.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  4.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  1.60000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -8.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  	(  	(  	(  	(  1.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -4.00000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  3.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  1.20000000000000000e+01 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  	(  4.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  8.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  1.60000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  2.40000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  1.60000000000000000e+01 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  4.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  4.00000000000000000e+00 * 	(  Q0 * 	(  TX0 * x1 )
 )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 - 	(  -1.00000000000000000e+00 * 	(  y0 * 	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  	(  	(  1.20000000000000000e+01 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -2.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * TX0 )
 + 	(  	(  -1.20000000000000000e+01 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -1.20000000000000000e+01 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * x1 )
 + 	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  4.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  1.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  8.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  -2.40000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -2.40000000000000000e+01 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  4.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  1.60000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 + 	(  1.20000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  4.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  -2.40000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -2.40000000000000000e+01 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  7.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.40000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  3.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  4.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  1.60000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -8.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  	(  	(  	(  	(  1.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -4.00000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  3.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  1.20000000000000000e+01 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  	(  4.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  8.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  1.60000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  2.40000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  1.60000000000000000e+01 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  4.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  4.00000000000000000e+00 * 	(  Q0 * 	(  TX0 * x1 )
 )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 * DT )
 )
 )
 )
 )
 + mzero )
 ;

	double  x2 = 	(  	(  	(  -1.00000000000000000e+00 * x0 )
 + 	(  2.00000000000000000e+00 * x1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvx + 	(  -1.00000000000000000e+00 * iBx )
 )
 )
 )
 )
 )
 ;

	double  iBy = 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  0.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  2.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * x1 )
 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 - 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  2.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * x1 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 + 	(  	(  	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -2.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  -2.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * x2 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * 	(  TX0 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  x2 * 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 - 	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -2.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  -2.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * x1 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * 	(  TX0 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  x1 * 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 + 0.00000000000000000e+00 )
 )
 * DT )
 )
 )
 )
 ;

	double  y2 = 	(  	(  	(  -1.00000000000000000e+00 * y0 )
 + 	(  2.00000000000000000e+00 * y1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvy + 	(  -1.00000000000000000e+00 * iBy )
 )
 )
 )
 )
 )
 ;

	double  iBz = 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  	(  	(  -1.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  y2 * 	(  z1 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) + 	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -4.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 + 	(  	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  	(  	(  	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) + 	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 * Q0 )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  1.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  6.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -1.60000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  5.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * x2 )
 + 	(  	(  	(  	(  	(  	(  -4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -4.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  1.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  6.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  1.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  	(  	(  6.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -1.60000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  1.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  5.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * x2 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  Q0 * TX0 )
 + 	(  Q0 * x2 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 )
 )
 - 	(  -1.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  y1 * 	(  z1 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) + 	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -4.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 + 	(  	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  	(  	(  	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) + 	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 * Q0 )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  1.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  6.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -1.60000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  5.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * x2 )
 + 	(  	(  	(  	(  	(  	(  -4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -4.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  1.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  6.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  1.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  	(  	(  6.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -1.60000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  1.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  5.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * x2 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  Q0 * TX0 )
 + 	(  Q0 * x2 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 + 	(  	(  	(  b0 * 	(  r0 * 	log ( 	(  TX0 + x2 )
 )
 )
 )
 - 	(  b0 * 	(  r0 * 	log ( 	(  TX0 + x1 )
 )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 * DT )
 )
 )
 )
 )
 ;

	double  z2 = 	(  	(  	(  -1.00000000000000000e+00 * z0 )
 + 	(  2.00000000000000000e+00 * z1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvz + 	(  -1.00000000000000000e+00 * iBz )
 )
 )
 )
 )
 )
 ;

	double  newvx = 	(  	(  x2 - x1 )
 / DT )
 ;

	double  newvy = 	(  	(  y2 - y1 )
 / DT )
 ;

	double  newvz = 	(  	(  z2 - z1 )
 / DT )
 ;

	double  newxx = 	(  x2 - XO )
 ;

	double  newxy = 	(  y2 - YO )
 ;

	double  newxz = 	(  	(  z2 + zmid )
 - ZO )
 ;

((local_particle_head)[0] = newxx);
((local_particle_head)[1] = newxy);
((local_particle_head)[2] = newxz);
((local_particle_head)[3] = newvx);
((local_particle_head)[4] = newvy);
((local_particle_head)[5] = newvz);
}{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

	if (  	(  cid < load0 )
  ){  
		((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
] = (local_particle_head)[stmpg1]);

	}else{
		0;

	 }

}
}}
0;
}	__syncthreads (  )
;

	}else{
		0;

	 }

}
}{
	long  allgid ;

	for ((allgid = 0) ; 	(  allgid < numgrid )
 ; (allgid = 	(  allgid + 1 )
))
	{
	int  new_load_tmp = (xyzw)[	(  4 * 	(  	(  __idy * numgrid )
 + allgid )
 )
] ;

	long  c_gid = allgid ;

(cr_allgid = allgid);
(use_local_particle_position = 0);
(mdx = 	(  c_gid % XLEN )
);
(mdy = 	(  	(  c_gid / XLEN )
 % YLEN )
);
(mdz = 	(  c_gid / 	(  XLEN * YLEN )
 )
);
	int  load0 = new_load_tmp ;

	int  new_load = new_load_tmp ;

	const long  global_idy_tmp = __idy ;

	if (  load0  ){  
			double  TX0 = Tori_X0 ;

	long  i_idy = __idy ;

	double  XO = (xoffset)[i_idy] ;

	double  YO = (yoffset)[i_idy] ;

	double  ZO = (zoffset)[i_idy] ;

	double  Midx = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[0] )
):(mdx)) ;

	double  Midy = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[1] )
):(mdy)) ;

	double  Midz = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[2] )
):(mdz)) ;

	if (  	(  Midx < 0 )
  ){  
		(Midx = 0);

	}else{
		0;

	 }

	if (  	(  Midy < 0 )
  ){  
		(Midy = 0);

	}else{
		0;

	 }

	if (  	(  Midz < 0 )
  ){  
		(Midz = 0);

	}else{
		0;

	 }

	if (  	(  Midx > 	(  XLEN - 1 )
 )
  ){  
		(Midx = 	(  XLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midy > 	(  YLEN - 1 )
 )
  ){  
		(Midy = 	(  YLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midz > 	(  ZLEN - 1 )
 )
  ){  
		(Midz = 	(  ZLEN - 1 )
);

	}else{
		0;

	 }

	int  iMidx = Midx ;

	int  iMidy = Midy ;

	int  iMidz = Midz ;

	int  Bidx = 	(  Midx - 1 )
 ;

	int  Bidy = 	(  Midy - 1 )
 ;

	int  Bidz = 	(  Midz - 1 )
 ;

	int  bBidx = 	(  Midx - 2 )
 ;

	int  bBidy = 	(  Midy - 2 )
 ;

	int  bBidz = 	(  Midz - 2 )
 ;

	double  QE_MASS = 	(  Charge0 / Mass0 )
 ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

{
	long  xyzz ;

	for ((xyzz = 0) ; 	(  xyzz < 4 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
	long  xyzy ;

	for ((xyzy = 0) ; 	(  xyzy < 4 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
	long  xyzx ;

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  4 * 	(  xyzy + 	(  4 * xyzz )
 )
 )
 )
 ;

{
	long  MYGEN1139 = 0 ;

	for (0 ; 	(  MYGEN1139 < 	(  3 * 4 )
 )
 ; (MYGEN1139 = 	(  MYGEN1139 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1139 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 4 )
 )
  ){  
		((	(  shE0 + total_idx )
)[ridx] = (	(  fieldE + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  Bidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + Bidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + Bidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1141 = 0 ;

	for (0 ; 	(  MYGEN1141 < 	(  3 * 4 )
 )
 ; (MYGEN1141 = 	(  MYGEN1141 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1141 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 4 )
 )
  ){  
		((	(  shE1 + total_idx )
)[ridx] = (	(  fieldE1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  Bidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + Bidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + Bidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}{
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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

}
}}
}}
}	__syncthreads (  )
;
{
	int  g_inner ;

	for ((g_inner = 0) ; 	(  g_inner < load0 )
 ; (g_inner = 	(  g_inner + __xlen )
))
	{
	double  simd_mask = 1 ;

	int  g = 	(  g_inner + __idx )
 ;

	int  _gen_long_for_opt_loop_already_idx_0 = 	(  g >= load0 )
 ;

	double   local_particle_head  [6];
{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

((local_particle_head)[stmpg1] = ((	(  cid < load0 )
)?((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
]):((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  g_inner * 6 )
 )
])));
}
}	double  xx1 = (local_particle_head)[0] ;

	double  xy1 = (local_particle_head)[1] ;

	double  xz1 = (local_particle_head)[2] ;

	double  vx0 = (local_particle_head)[3] ;

	double  vy0 = (local_particle_head)[4] ;

	double  vz0 = (local_particle_head)[5] ;

	double  rx = 	(  xx1 - Midx )
 ;

	double  ry = 	(  xy1 - Midy )
 ;

	double  rz = 	(  xz1 - Midz )
 ;

	double  xx0 = 	(  xx1 - 	(  Deltat * vx0 )
 )
 ;

	double  xy0 = 	(  xy1 - 	(  Deltat * vy0 )
 )
 ;

	double  xz0 = 	(  xz1 - 	(  Deltat * vz0 )
 )
 ;

	double   fEx  [4];
	double   fEy  [4];
	double   fEz  [4];
	double   fdEx  [3];
	double   fdEy  [3];
	double   fdEz  [3];
	double  AllEx = 0 ;

	double  AllEy = 0 ;

	double  AllEz = 0 ;

((fEx)[0] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEy)[0] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEz)[0] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEx)[1] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 )
 )
 )
 )
);
((fEy)[1] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 )
 )
 )
 )
);
((fEz)[1] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 )
 )
 )
 )
);
((fEx)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx )
 + ({
	double  tmppowvar = rx ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((fEy)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry )
 + ({
	double  tmppowvar = ry ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((fEz)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz )
 + ({
	double  tmppowvar = rz ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((fEx)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEy)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEz)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fdEx)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 )
);
((fdEy)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 )
);
((fdEz)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 )
);
((fdEx)[1] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 )
 )
);
((fdEy)[1] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 )
 )
);
((fdEz)[1] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 )
 )
);
((fdEx)[2] = 	(  5.00000000000000000e-01 * rx )
);
((fdEy)[2] = 	(  5.00000000000000000e-01 * ry )
);
((fdEz)[2] = 	(  5.00000000000000000e-01 * rz )
);
{
	long  idz ;

	for ((idz = 0) ; 	(  idz < 4 )
 ; (idz = 	(  idz + 1 )
))
	{
{
	long  idy ;

	for ((idy = 0) ; 	(  idy < 4 )
 ; (idy = 	(  idy + 1 )
))
	{
{
	long  idx ;

	for ((idx = 0) ; 	(  idx < 3 )
 ; (idx = 	(  idx + 1 )
))
	{
(AllEx = 	(  AllEx + 	(  (shE0)[	(  0 + 	(  3 * 	(  idx + 	(  4 * 	(  idy + 	(  idz * 4 )
 )
 )
 )
 )
 )
] * 	(  (fdEx)[idx] * 	(  (fEy)[idy] * (fEz)[idz] )
 )
 )
 )
);
(AllEy = 	(  AllEy + 	(  (shE0)[	(  1 + 	(  3 * 	(  idz + 	(  4 * 	(  idx + 	(  idy * 4 )
 )
 )
 )
 )
 )
] * 	(  (fdEy)[idx] * 	(  (fEz)[idy] * (fEx)[idz] )
 )
 )
 )
);
(AllEz = 	(  AllEz + 	(  (shE0)[	(  2 + 	(  3 * 	(  idy + 	(  4 * 	(  idz + 	(  idx * 4 )
 )
 )
 )
 )
 )
] * 	(  (fdEz)[idx] * 	(  (fEx)[idy] * (fEy)[idz] )
 )
 )
 )
);
}
}}
}}
}(AllEx = 0);
(AllEy = 0);
(AllEz = 0);
	double  allincfvx ;

	double  allincfvy ;

	double  allincfvz ;

(allincfvx = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEx )
 )
);
(allincfvy = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEy )
 )
);
(allincfvz = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEz )
 )
);
	double  DT = Deltat ;

{
	double  x0 ;

(x0 = 	(  xx0 + XO )
);
	double  y0 = 	(  xy0 + YO )
 ;

	double  z0 = 	(  	(  xz0 + ZO )
 - zmid )
 ;

	double  x1 = 	(  xx1 + XO )
 ;

	double  y1 = 	(  xy1 + YO )
 ;

	double  z1 = 	(  	(  xz1 + ZO )
 - zmid )
 ;

	double  mzero = 0.00000000000000000e+00 ;

	double  iBx = 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  	(  	(  b0 * 	(  r0 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  TX0 + x1 )
 ;

tmppowvar;
}) )
 * z1 )
 )
 )
 - 	(  b0 * 	(  r0 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  TX0 + x1 )
 ;

tmppowvar;
}) )
 * z0 )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  y1 * 	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  	(  	(  1.20000000000000000e+01 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -2.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * TX0 )
 + 	(  	(  -1.20000000000000000e+01 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -1.20000000000000000e+01 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * x1 )
 + 	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  4.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  1.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  8.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  -2.40000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -2.40000000000000000e+01 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  4.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  1.60000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 + 	(  1.20000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  4.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  -2.40000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -2.40000000000000000e+01 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  7.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.40000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  3.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  4.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  1.60000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -8.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  	(  	(  	(  	(  1.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -4.00000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  3.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  1.20000000000000000e+01 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  	(  4.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  8.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  1.60000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  2.40000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  1.60000000000000000e+01 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  4.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  4.00000000000000000e+00 * 	(  Q0 * 	(  TX0 * x1 )
 )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 - 	(  -1.00000000000000000e+00 * 	(  y0 * 	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  	(  	(  1.20000000000000000e+01 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -2.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * TX0 )
 + 	(  	(  -1.20000000000000000e+01 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -1.20000000000000000e+01 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * x1 )
 + 	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  4.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  1.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  8.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  -2.40000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -2.40000000000000000e+01 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  4.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  1.60000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 + 	(  1.20000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  4.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  -2.40000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -2.40000000000000000e+01 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  7.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.40000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  3.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  4.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  1.60000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -8.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  	(  	(  	(  	(  1.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -4.00000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  3.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  1.20000000000000000e+01 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  	(  4.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  8.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  1.60000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  2.40000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  1.60000000000000000e+01 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  4.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  4.00000000000000000e+00 * 	(  Q0 * 	(  TX0 * x1 )
 )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 * DT )
 )
 )
 )
 )
 + mzero )
 ;

	double  x2 = 	(  	(  	(  -1.00000000000000000e+00 * x0 )
 + 	(  2.00000000000000000e+00 * x1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvx + 	(  -1.00000000000000000e+00 * iBx )
 )
 )
 )
 )
 )
 ;

	double  iBy = 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  0.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  2.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * x1 )
 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 - 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  2.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * x1 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 + 	(  	(  	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -2.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  -2.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * x2 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * 	(  TX0 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  x2 * 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 - 	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -2.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  -2.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * x1 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * 	(  TX0 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  x1 * 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 + 0.00000000000000000e+00 )
 )
 * DT )
 )
 )
 )
 ;

	double  y2 = 	(  	(  	(  -1.00000000000000000e+00 * y0 )
 + 	(  2.00000000000000000e+00 * y1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvy + 	(  -1.00000000000000000e+00 * iBy )
 )
 )
 )
 )
 )
 ;

	double  iBz = 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  	(  	(  -1.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  y2 * 	(  z1 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) + 	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -4.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 + 	(  	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  	(  	(  	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) + 	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 * Q0 )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  1.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  6.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -1.60000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  5.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * x2 )
 + 	(  	(  	(  	(  	(  	(  -4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -4.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  1.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  6.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  1.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  	(  	(  6.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -1.60000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  1.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  5.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * x2 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  Q0 * TX0 )
 + 	(  Q0 * x2 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 )
 )
 - 	(  -1.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  y1 * 	(  z1 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) + 	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -4.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 + 	(  	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  	(  	(  	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) + 	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 * Q0 )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  1.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  6.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -1.60000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  5.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * x2 )
 + 	(  	(  	(  	(  	(  	(  -4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -4.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  1.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  6.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  1.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  	(  	(  6.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -1.60000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  1.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  5.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * x2 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  Q0 * TX0 )
 + 	(  Q0 * x2 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 + 	(  	(  	(  b0 * 	(  r0 * 	log ( 	(  TX0 + x2 )
 )
 )
 )
 - 	(  b0 * 	(  r0 * 	log ( 	(  TX0 + x1 )
 )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 * DT )
 )
 )
 )
 )
 ;

	double  z2 = 	(  	(  	(  -1.00000000000000000e+00 * z0 )
 + 	(  2.00000000000000000e+00 * z1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvz + 	(  -1.00000000000000000e+00 * iBz )
 )
 )
 )
 )
 )
 ;

	double  newvx = 	(  	(  x2 - x1 )
 / DT )
 ;

	double  newvy = 	(  	(  y2 - y1 )
 / DT )
 ;

	double  newvz = 	(  	(  z2 - z1 )
 / DT )
 ;

	double  newxx = 	(  x2 - XO )
 ;

	double  newxy = 	(  y2 - YO )
 ;

	double  newxz = 	(  	(  z2 + zmid )
 - ZO )
 ;

((local_particle_head)[0] = newxx);
((local_particle_head)[1] = newxy);
((local_particle_head)[2] = newxz);
((local_particle_head)[3] = newvx);
((local_particle_head)[4] = newvy);
((local_particle_head)[5] = newvz);
}{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

	if (  	(  cid < load0 )
  ){  
		((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
] = (local_particle_head)[stmpg1]);

	}else{
		0;

	 }

}
}}
0;
}	__syncthreads (  )
;

	}else{
		0;

	 }

	if (  	(  load0 != new_load )
  ){  
		((xyzw)[	(  4 * 	(  	(  __idy * numgrid )
 + allgid )
 )
] = new_load);

	}else{
		0;

	 }

}
}}

#ifdef IDX_LOCAL_XLEN
#undef IDX_LOCAL_XLEN 
#endif
#define IDX_LOCAL_XLEN 32
__global__ void  cuda_slab_midp_nr_vlo (double *  inoutput ,int *  xyzw ,double *  cu_cache ,int *  cu_xyzw ,int *  xoffset ,int *  yoffset ,int *  zoffset ,double *  fieldE ,double *  fieldB ,double *  fieldB1 ,double *  fieldE1 ,double *  FoutJ ,long  XLEN ,long  YLEN ,long  ZLEN ,int  ovlp ,long  numvec ,int  num_ele ,long  grid_cache_len ,long  cu_cache_length ,double  DELTA_X ,double  DELTA_Y ,double  DELTA_Z ,double  Mass0 ,double  Charge0 ,double  Deltat ,double  Tori_X0 ,double  r0 ,double  MIN_R0 ,double  Q0 ,double  b0 ,double  zmid ){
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

	long  numgrid = 	(  XLEN * 	(  YLEN * ZLEN )
 )
 ;

	long  numallgrid = 	(  	(  XLEN + 	(  ovlp + ovlp )
 )
 * 	(  	(  YLEN + 	(  ovlp + ovlp )
 )
 * 	(  ZLEN + 	(  ovlp + ovlp )
 )
 )
 )
 ;

	long  blk_len = 	(  numallgrid * num_ele )
 ;

	long  blk_len_x = 	(  XLEN + 	(  ovlp + ovlp )
 )
 ;

	long  blk_len_y = 	(  YLEN + 	(  ovlp + ovlp )
 )
 ;

	long  blk_len_z = 	(  ZLEN + 	(  ovlp + ovlp )
 )
 ;

	long  numgrid_cu = 	(  numgrid * numvec )
 ;

	long  grid_base_offset = 	(  __idy * 	(  numgrid * 	(  grid_cache_len * 6 )
 )
 )
 ;

	int  cu_load = (cu_xyzw)[	(  4 * __idy )
] ;

	int  call_sort = 1 ;

	int  cr_allgid = 0 ;

	int  use_local_particle_position = 1 ;

	int  mdx ;

	int  mdy ;

	int  mdz ;

	__shared__ double   shE0  [192];
	__shared__ double   shE1  [192];
{
	long  l1 ;

	for ((l1 = 0) ; 	(  l1 < cu_load )
 ; (l1 = 	(  l1 + 1 )
))
	{
	long  load0 = 1 ;

	long  new_load = load0 ;

	const long  global_idy_tmp = __idy ;

(use_local_particle_position = 1);
	if (  load0  ){  
			double  TX0 = Tori_X0 ;

	long  i_idy = __idy ;

	double  XO = (xoffset)[i_idy] ;

	double  YO = (yoffset)[i_idy] ;

	double  ZO = (zoffset)[i_idy] ;

	double  Midx = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[0] )
):(mdx)) ;

	double  Midy = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[1] )
):(mdy)) ;

	double  Midz = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[2] )
):(mdz)) ;

	if (  	(  Midx < 0 )
  ){  
		(Midx = 0);

	}else{
		0;

	 }

	if (  	(  Midy < 0 )
  ){  
		(Midy = 0);

	}else{
		0;

	 }

	if (  	(  Midz < 0 )
  ){  
		(Midz = 0);

	}else{
		0;

	 }

	if (  	(  Midx > 	(  XLEN - 1 )
 )
  ){  
		(Midx = 	(  XLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midy > 	(  YLEN - 1 )
 )
  ){  
		(Midy = 	(  YLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midz > 	(  ZLEN - 1 )
 )
  ){  
		(Midz = 	(  ZLEN - 1 )
);

	}else{
		0;

	 }

	int  iMidx = Midx ;

	int  iMidy = Midy ;

	int  iMidz = Midz ;

	int  Bidx = 	(  Midx - 1 )
 ;

	int  Bidy = 	(  Midy - 1 )
 ;

	int  Bidz = 	(  Midz - 1 )
 ;

	int  bBidx = 	(  Midx - 2 )
 ;

	int  bBidy = 	(  Midy - 2 )
 ;

	int  bBidz = 	(  Midz - 2 )
 ;

	double  QE_MASS = 	(  Charge0 / Mass0 )
 ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

{
	long  xyzz ;

	for ((xyzz = 0) ; 	(  xyzz < 4 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
	long  xyzy ;

	for ((xyzy = 0) ; 	(  xyzy < 4 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
	long  xyzx ;

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  4 * 	(  xyzy + 	(  4 * xyzz )
 )
 )
 )
 ;

{
	long  MYGEN1157 = 0 ;

	for (0 ; 	(  MYGEN1157 < 	(  3 * 4 )
 )
 ; (MYGEN1157 = 	(  MYGEN1157 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1157 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 4 )
 )
  ){  
		((	(  shE0 + total_idx )
)[ridx] = (	(  fieldE + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  Bidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + Bidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + Bidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1159 = 0 ;

	for (0 ; 	(  MYGEN1159 < 	(  3 * 4 )
 )
 ; (MYGEN1159 = 	(  MYGEN1159 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1159 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 4 )
 )
  ){  
		((	(  shE1 + total_idx )
)[ridx] = (	(  fieldE1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  Bidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + Bidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + Bidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}{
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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

}
}}
}}
}	__syncthreads (  )
;
{
	int  g_inner ;

	for ((g_inner = 0) ; 	(  g_inner < load0 )
 ; (g_inner = 	(  g_inner + __xlen )
))
	{
	double  simd_mask = 1 ;

	int  g = 	(  g_inner + __idx )
 ;

	int  _gen_long_for_opt_loop_already_idx_0 = 	(  g >= load0 )
 ;

	double   local_particle_head  [6];
{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

((local_particle_head)[stmpg1] = ((	(  cid < load0 )
)?((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
]):((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  g_inner * 6 )
 )
])));
}
}	double  xx1 = (local_particle_head)[0] ;

	double  xy1 = (local_particle_head)[1] ;

	double  xz1 = (local_particle_head)[2] ;

	double  vx0 = (local_particle_head)[3] ;

	double  vy0 = (local_particle_head)[4] ;

	double  vz0 = (local_particle_head)[5] ;

	double  rx = 	(  xx1 - Midx )
 ;

	double  ry = 	(  xy1 - Midy )
 ;

	double  rz = 	(  xz1 - Midz )
 ;

	double  xx0 = 	(  xx1 - 	(  Deltat * vx0 )
 )
 ;

	double  xy0 = 	(  xy1 - 	(  Deltat * vy0 )
 )
 ;

	double  xz0 = 	(  xz1 - 	(  Deltat * vz0 )
 )
 ;

	double   fEx  [4];
	double   fEy  [4];
	double   fEz  [4];
	double   fdEx  [3];
	double   fdEy  [3];
	double   fdEz  [3];
	double  AllEx = 0 ;

	double  AllEy = 0 ;

	double  AllEz = 0 ;

((fEx)[0] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEy)[0] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEz)[0] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEx)[1] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 )
 )
 )
 )
);
((fEy)[1] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 )
 )
 )
 )
);
((fEz)[1] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 )
 )
 )
 )
);
((fEx)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx )
 + ({
	double  tmppowvar = rx ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((fEy)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry )
 + ({
	double  tmppowvar = ry ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((fEz)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz )
 + ({
	double  tmppowvar = rz ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((fEx)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEy)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEz)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fdEx)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 )
);
((fdEy)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 )
);
((fdEz)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 )
);
((fdEx)[1] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 )
 )
);
((fdEy)[1] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 )
 )
);
((fdEz)[1] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 )
 )
);
((fdEx)[2] = 	(  5.00000000000000000e-01 * rx )
);
((fdEy)[2] = 	(  5.00000000000000000e-01 * ry )
);
((fdEz)[2] = 	(  5.00000000000000000e-01 * rz )
);
{
	long  idz ;

	for ((idz = 0) ; 	(  idz < 4 )
 ; (idz = 	(  idz + 1 )
))
	{
{
	long  idy ;

	for ((idy = 0) ; 	(  idy < 4 )
 ; (idy = 	(  idy + 1 )
))
	{
{
	long  idx ;

	for ((idx = 0) ; 	(  idx < 3 )
 ; (idx = 	(  idx + 1 )
))
	{
(AllEx = 	(  AllEx + 	(  (shE0)[	(  0 + 	(  3 * 	(  idx + 	(  4 * 	(  idy + 	(  idz * 4 )
 )
 )
 )
 )
 )
] * 	(  (fdEx)[idx] * 	(  (fEy)[idy] * (fEz)[idz] )
 )
 )
 )
);
(AllEy = 	(  AllEy + 	(  (shE0)[	(  1 + 	(  3 * 	(  idz + 	(  4 * 	(  idx + 	(  idy * 4 )
 )
 )
 )
 )
 )
] * 	(  (fdEy)[idx] * 	(  (fEz)[idy] * (fEx)[idz] )
 )
 )
 )
);
(AllEz = 	(  AllEz + 	(  (shE0)[	(  2 + 	(  3 * 	(  idy + 	(  4 * 	(  idz + 	(  idx * 4 )
 )
 )
 )
 )
 )
] * 	(  (fdEz)[idx] * 	(  (fEx)[idy] * (fEy)[idz] )
 )
 )
 )
);
}
}}
}}
}(AllEx = 0);
(AllEy = 0);
(AllEz = 0);
	double  allincfvx ;

	double  allincfvy ;

	double  allincfvz ;

(allincfvx = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEx )
 )
);
(allincfvy = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEy )
 )
);
(allincfvz = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEz )
 )
);
	double  DT = Deltat ;

{
	double  x0 ;

(x0 = 	(  xx0 + XO )
);
	double  y0 = 	(  xy0 + YO )
 ;

	double  z0 = 	(  	(  xz0 + ZO )
 - zmid )
 ;

	double  x1 = 	(  xx1 + XO )
 ;

	double  y1 = 	(  xy1 + YO )
 ;

	double  z1 = 	(  	(  xz1 + ZO )
 - zmid )
 ;

	double  mzero = 0.00000000000000000e+00 ;

	double  iBx = 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  	(  	(  b0 * 	(  r0 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  TX0 + x1 )
 ;

tmppowvar;
}) )
 * z1 )
 )
 )
 - 	(  b0 * 	(  r0 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  TX0 + x1 )
 ;

tmppowvar;
}) )
 * z0 )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  y1 * 	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  	(  	(  1.20000000000000000e+01 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -2.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * TX0 )
 + 	(  	(  -1.20000000000000000e+01 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -1.20000000000000000e+01 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * x1 )
 + 	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  4.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  1.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  8.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  -2.40000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -2.40000000000000000e+01 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  4.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  1.60000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 + 	(  1.20000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  4.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  -2.40000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -2.40000000000000000e+01 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  7.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.40000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  3.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  4.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  1.60000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -8.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  	(  	(  	(  	(  1.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -4.00000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  3.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  1.20000000000000000e+01 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  	(  4.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  8.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  1.60000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  2.40000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  1.60000000000000000e+01 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  4.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  4.00000000000000000e+00 * 	(  Q0 * 	(  TX0 * x1 )
 )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 - 	(  -1.00000000000000000e+00 * 	(  y0 * 	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  	(  	(  1.20000000000000000e+01 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -2.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * TX0 )
 + 	(  	(  -1.20000000000000000e+01 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -1.20000000000000000e+01 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * x1 )
 + 	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  4.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  1.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  8.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  -2.40000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -2.40000000000000000e+01 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  4.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  1.60000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 + 	(  1.20000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  4.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  -2.40000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -2.40000000000000000e+01 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  7.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.40000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  3.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  4.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  1.60000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -8.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  	(  	(  	(  	(  1.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -4.00000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  3.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  1.20000000000000000e+01 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  	(  4.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  8.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  1.60000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  2.40000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  1.60000000000000000e+01 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  4.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  4.00000000000000000e+00 * 	(  Q0 * 	(  TX0 * x1 )
 )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 * DT )
 )
 )
 )
 )
 + mzero )
 ;

	double  x2 = 	(  	(  	(  -1.00000000000000000e+00 * x0 )
 + 	(  2.00000000000000000e+00 * x1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvx + 	(  -1.00000000000000000e+00 * iBx )
 )
 )
 )
 )
 )
 ;

	double  iBy = 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  0.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  2.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * x1 )
 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 - 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  2.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * x1 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 + 	(  	(  	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -2.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  -2.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * x2 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * 	(  TX0 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  x2 * 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 - 	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -2.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  -2.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * x1 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * 	(  TX0 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  x1 * 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 + 0.00000000000000000e+00 )
 )
 * DT )
 )
 )
 )
 ;

	double  y2 = 	(  	(  	(  -1.00000000000000000e+00 * y0 )
 + 	(  2.00000000000000000e+00 * y1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvy + 	(  -1.00000000000000000e+00 * iBy )
 )
 )
 )
 )
 )
 ;

	double  iBz = 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  	(  	(  -1.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  y2 * 	(  z1 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) + 	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -4.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 + 	(  	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  	(  	(  	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) + 	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 * Q0 )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  1.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  6.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -1.60000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  5.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * x2 )
 + 	(  	(  	(  	(  	(  	(  -4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -4.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  1.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  6.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  1.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  	(  	(  6.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -1.60000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  1.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  5.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * x2 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  Q0 * TX0 )
 + 	(  Q0 * x2 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 )
 )
 - 	(  -1.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  y1 * 	(  z1 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) + 	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -4.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 + 	(  	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  	(  	(  	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) + 	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 * Q0 )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  1.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  6.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -1.60000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  5.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * x2 )
 + 	(  	(  	(  	(  	(  	(  -4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -4.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  1.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  6.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  1.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  	(  	(  6.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -1.60000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  1.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  5.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * x2 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  Q0 * TX0 )
 + 	(  Q0 * x2 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 + 	(  	(  	(  b0 * 	(  r0 * 	log ( 	(  TX0 + x2 )
 )
 )
 )
 - 	(  b0 * 	(  r0 * 	log ( 	(  TX0 + x1 )
 )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 * DT )
 )
 )
 )
 )
 ;

	double  z2 = 	(  	(  	(  -1.00000000000000000e+00 * z0 )
 + 	(  2.00000000000000000e+00 * z1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvz + 	(  -1.00000000000000000e+00 * iBz )
 )
 )
 )
 )
 )
 ;

	double  newvx = 	(  	(  x2 - x1 )
 / DT )
 ;

	double  newvy = 	(  	(  y2 - y1 )
 / DT )
 ;

	double  newvz = 	(  	(  z2 - z1 )
 / DT )
 ;

	double  newxx = 	(  x2 - XO )
 ;

	double  newxy = 	(  y2 - YO )
 ;

	double  newxz = 	(  	(  z2 + zmid )
 - ZO )
 ;

((local_particle_head)[0] = newxx);
((local_particle_head)[1] = newxy);
((local_particle_head)[2] = newxz);
((local_particle_head)[3] = newvx);
((local_particle_head)[4] = newvy);
((local_particle_head)[5] = newvz);
}{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

	if (  	(  cid < load0 )
  ){  
		((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
] = (local_particle_head)[stmpg1]);

	}else{
		0;

	 }

}
}}
0;
}	__syncthreads (  )
;

	}else{
		0;

	 }

}
}{
	long  allgid ;

	for ((allgid = 0) ; 	(  allgid < numgrid )
 ; (allgid = 	(  allgid + 1 )
))
	{
	int  new_load_tmp = (xyzw)[	(  4 * 	(  	(  __idy * numgrid )
 + allgid )
 )
] ;

	long  c_gid = allgid ;

(cr_allgid = allgid);
(use_local_particle_position = 0);
(mdx = 	(  c_gid % XLEN )
);
(mdy = 	(  	(  c_gid / XLEN )
 % YLEN )
);
(mdz = 	(  c_gid / 	(  XLEN * YLEN )
 )
);
	int  load0 = new_load_tmp ;

	int  new_load = new_load_tmp ;

	const long  global_idy_tmp = __idy ;

	if (  load0  ){  
			double  TX0 = Tori_X0 ;

	long  i_idy = __idy ;

	double  XO = (xoffset)[i_idy] ;

	double  YO = (yoffset)[i_idy] ;

	double  ZO = (zoffset)[i_idy] ;

	double  Midx = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[0] )
):(mdx)) ;

	double  Midy = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[1] )
):(mdy)) ;

	double  Midz = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[2] )
):(mdz)) ;

	if (  	(  Midx < 0 )
  ){  
		(Midx = 0);

	}else{
		0;

	 }

	if (  	(  Midy < 0 )
  ){  
		(Midy = 0);

	}else{
		0;

	 }

	if (  	(  Midz < 0 )
  ){  
		(Midz = 0);

	}else{
		0;

	 }

	if (  	(  Midx > 	(  XLEN - 1 )
 )
  ){  
		(Midx = 	(  XLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midy > 	(  YLEN - 1 )
 )
  ){  
		(Midy = 	(  YLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midz > 	(  ZLEN - 1 )
 )
  ){  
		(Midz = 	(  ZLEN - 1 )
);

	}else{
		0;

	 }

	int  iMidx = Midx ;

	int  iMidy = Midy ;

	int  iMidz = Midz ;

	int  Bidx = 	(  Midx - 1 )
 ;

	int  Bidy = 	(  Midy - 1 )
 ;

	int  Bidz = 	(  Midz - 1 )
 ;

	int  bBidx = 	(  Midx - 2 )
 ;

	int  bBidy = 	(  Midy - 2 )
 ;

	int  bBidz = 	(  Midz - 2 )
 ;

	double  QE_MASS = 	(  Charge0 / Mass0 )
 ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

{
	long  xyzz ;

	for ((xyzz = 0) ; 	(  xyzz < 4 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
	long  xyzy ;

	for ((xyzy = 0) ; 	(  xyzy < 4 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
	long  xyzx ;

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  4 * 	(  xyzy + 	(  4 * xyzz )
 )
 )
 )
 ;

{
	long  MYGEN1175 = 0 ;

	for (0 ; 	(  MYGEN1175 < 	(  3 * 4 )
 )
 ; (MYGEN1175 = 	(  MYGEN1175 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1175 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 4 )
 )
  ){  
		((	(  shE0 + total_idx )
)[ridx] = (	(  fieldE + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  Bidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + Bidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + Bidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1177 = 0 ;

	for (0 ; 	(  MYGEN1177 < 	(  3 * 4 )
 )
 ; (MYGEN1177 = 	(  MYGEN1177 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1177 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 4 )
 )
  ){  
		((	(  shE1 + total_idx )
)[ridx] = (	(  fieldE1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  Bidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + Bidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + Bidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}{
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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

}
}}
}}
}	__syncthreads (  )
;
{
	int  g_inner ;

	for ((g_inner = 0) ; 	(  g_inner < load0 )
 ; (g_inner = 	(  g_inner + __xlen )
))
	{
	double  simd_mask = 1 ;

	int  g = 	(  g_inner + __idx )
 ;

	int  _gen_long_for_opt_loop_already_idx_0 = 	(  g >= load0 )
 ;

	double   local_particle_head  [6];
{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

((local_particle_head)[stmpg1] = ((	(  cid < load0 )
)?((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
]):((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  g_inner * 6 )
 )
])));
}
}	double  xx1 = (local_particle_head)[0] ;

	double  xy1 = (local_particle_head)[1] ;

	double  xz1 = (local_particle_head)[2] ;

	double  vx0 = (local_particle_head)[3] ;

	double  vy0 = (local_particle_head)[4] ;

	double  vz0 = (local_particle_head)[5] ;

	double  rx = 	(  xx1 - Midx )
 ;

	double  ry = 	(  xy1 - Midy )
 ;

	double  rz = 	(  xz1 - Midz )
 ;

	double  xx0 = 	(  xx1 - 	(  Deltat * vx0 )
 )
 ;

	double  xy0 = 	(  xy1 - 	(  Deltat * vy0 )
 )
 ;

	double  xz0 = 	(  xz1 - 	(  Deltat * vz0 )
 )
 ;

	double   fEx  [4];
	double   fEy  [4];
	double   fEz  [4];
	double   fdEx  [3];
	double   fdEy  [3];
	double   fdEz  [3];
	double  AllEx = 0 ;

	double  AllEy = 0 ;

	double  AllEz = 0 ;

((fEx)[0] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEy)[0] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEz)[0] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEx)[1] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 )
 )
 )
 )
);
((fEy)[1] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 )
 )
 )
 )
);
((fEz)[1] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 )
 )
 )
 )
);
((fEx)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx )
 + ({
	double  tmppowvar = rx ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((fEy)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry )
 + ({
	double  tmppowvar = ry ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((fEz)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz )
 + ({
	double  tmppowvar = rz ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((fEx)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEy)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fEz)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((fdEx)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 )
);
((fdEy)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 )
);
((fdEz)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 )
);
((fdEx)[1] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx )
 )
 )
 )
);
((fdEy)[1] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry )
 )
 )
 )
);
((fdEz)[1] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz )
 )
 )
 )
);
((fdEx)[2] = 	(  5.00000000000000000e-01 * rx )
);
((fdEy)[2] = 	(  5.00000000000000000e-01 * ry )
);
((fdEz)[2] = 	(  5.00000000000000000e-01 * rz )
);
{
	long  idz ;

	for ((idz = 0) ; 	(  idz < 4 )
 ; (idz = 	(  idz + 1 )
))
	{
{
	long  idy ;

	for ((idy = 0) ; 	(  idy < 4 )
 ; (idy = 	(  idy + 1 )
))
	{
{
	long  idx ;

	for ((idx = 0) ; 	(  idx < 3 )
 ; (idx = 	(  idx + 1 )
))
	{
(AllEx = 	(  AllEx + 	(  (shE0)[	(  0 + 	(  3 * 	(  idx + 	(  4 * 	(  idy + 	(  idz * 4 )
 )
 )
 )
 )
 )
] * 	(  (fdEx)[idx] * 	(  (fEy)[idy] * (fEz)[idz] )
 )
 )
 )
);
(AllEy = 	(  AllEy + 	(  (shE0)[	(  1 + 	(  3 * 	(  idz + 	(  4 * 	(  idx + 	(  idy * 4 )
 )
 )
 )
 )
 )
] * 	(  (fdEy)[idx] * 	(  (fEz)[idy] * (fEx)[idz] )
 )
 )
 )
);
(AllEz = 	(  AllEz + 	(  (shE0)[	(  2 + 	(  3 * 	(  idy + 	(  4 * 	(  idz + 	(  idx * 4 )
 )
 )
 )
 )
 )
] * 	(  (fdEz)[idx] * 	(  (fEx)[idy] * (fEy)[idz] )
 )
 )
 )
);
}
}}
}}
}(AllEx = 0);
(AllEy = 0);
(AllEz = 0);
	double  allincfvx ;

	double  allincfvy ;

	double  allincfvz ;

(allincfvx = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEx )
 )
);
(allincfvy = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEy )
 )
);
(allincfvz = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEz )
 )
);
	double  DT = Deltat ;

{
	double  x0 ;

(x0 = 	(  xx0 + XO )
);
	double  y0 = 	(  xy0 + YO )
 ;

	double  z0 = 	(  	(  xz0 + ZO )
 - zmid )
 ;

	double  x1 = 	(  xx1 + XO )
 ;

	double  y1 = 	(  xy1 + YO )
 ;

	double  z1 = 	(  	(  xz1 + ZO )
 - zmid )
 ;

	double  mzero = 0.00000000000000000e+00 ;

	double  iBx = 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  	(  	(  b0 * 	(  r0 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  TX0 + x1 )
 ;

tmppowvar;
}) )
 * z1 )
 )
 )
 - 	(  b0 * 	(  r0 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  TX0 + x1 )
 ;

tmppowvar;
}) )
 * z0 )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  y1 * 	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  	(  	(  1.20000000000000000e+01 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -2.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * TX0 )
 + 	(  	(  -1.20000000000000000e+01 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -1.20000000000000000e+01 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * x1 )
 + 	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  4.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  1.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  8.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  -2.40000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -2.40000000000000000e+01 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  4.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  1.60000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 + 	(  1.20000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  4.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  -2.40000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -2.40000000000000000e+01 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  7.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.40000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  3.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  4.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  1.60000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -8.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  	(  	(  	(  	(  1.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -4.00000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  3.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  1.20000000000000000e+01 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  	(  4.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  8.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  1.60000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  2.40000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  1.60000000000000000e+01 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  4.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  4.00000000000000000e+00 * 	(  Q0 * 	(  TX0 * x1 )
 )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 - 	(  -1.00000000000000000e+00 * 	(  y0 * 	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  	(  	(  1.20000000000000000e+01 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -2.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * TX0 )
 + 	(  	(  -1.20000000000000000e+01 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -1.20000000000000000e+01 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  b0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * x1 )
 + 	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  4.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  1.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  8.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  -2.40000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -2.40000000000000000e+01 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  4.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  1.60000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 + 	(  1.20000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  4.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  -2.40000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -2.40000000000000000e+01 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  7.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.40000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  3.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  4.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  1.60000000000000000e+01 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -8.00000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  4.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  	(  	(  	(  	(  1.20000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -4.00000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  3.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  1.20000000000000000e+01 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  	(  4.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  8.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  1.60000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  	(  	(  4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  4.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  2.40000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  1.60000000000000000e+01 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  4.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  4.00000000000000000e+00 * 	(  Q0 * 	(  TX0 * x1 )
 )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 * DT )
 )
 )
 )
 )
 + mzero )
 ;

	double  x2 = 	(  	(  	(  -1.00000000000000000e+00 * x0 )
 + 	(  2.00000000000000000e+00 * x1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvx + 	(  -1.00000000000000000e+00 * iBx )
 )
 )
 )
 )
 )
 ;

	double  iBy = 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  0.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  2.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * x1 )
 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 - 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * x1 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  2.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * x1 )
 )
 )
 * ({
	double  tmppowvar = z0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 + 	(  	(  	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -2.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  -2.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * x2 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * 	(  TX0 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  x2 * 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 - 	(  	(  	(  b0 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -2.00000000000000000e+00 * 	(  b0 * 	(  r0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  -2.00000000000000000e+00 * 	(  b0 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  2.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * TX0 )
 )
 )
 )
 * x1 )
 + 	(  	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x1 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * 	(  TX0 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  x1 * 	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 + 0.00000000000000000e+00 )
 )
 * DT )
 )
 )
 )
 ;

	double  y2 = 	(  	(  	(  -1.00000000000000000e+00 * y0 )
 + 	(  2.00000000000000000e+00 * y1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvy + 	(  -1.00000000000000000e+00 * iBy )
 )
 )
 )
 )
 )
 ;

	double  iBz = 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  	(  	(  -1.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  y2 * 	(  z1 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) + 	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -4.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 + 	(  	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  	(  	(  	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) + 	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 * Q0 )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  1.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  6.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -1.60000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  5.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * x2 )
 + 	(  	(  	(  	(  	(  	(  -4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -4.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  1.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  6.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  1.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  	(  	(  6.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -1.60000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  1.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  5.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * x2 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  Q0 * TX0 )
 + 	(  Q0 * x2 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 )
 )
 - 	(  -1.00000000000000000e+00 * 	(  b0 * 	(  ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  y1 * 	(  z1 * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  	(  	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) + 	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -4.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  	(  	(  6.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 + 	(  	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  	(  	(  	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) + 	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 * Q0 )
 + 	(  	(  	(  	(  -8.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -8.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  	(  	(  1.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  6.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  	(  -1.60000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 + 	(  5.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 * x2 )
 + 	(  	(  	(  	(  	(  	(  -4.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  -4.00000000000000000e+00 * 	(  r0 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 * Q0 )
 + 	(  	(  	(  	(  1.80000000000000000e+01 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  6.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -2.40000000000000000e+01 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  1.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  	(  	(  	(  6.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -1.60000000000000000e+01 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  1.00000000000000000e+01 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  5.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 + 	(  	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
 )
;
}) )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * 	(  Q0 * TX0 )
 )
 + 	(  	(  -4.00000000000000000e+00 * 	(  r0 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 + 	(  	(  	(  	(  	(  	(  2.00000000000000000e+00 * ({
	double  tmppowvar = r0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * ({
	double  tmppowvar = MIN_R0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 * Q0 )
 + 	(  	(  -8.00000000000000000e+00 * 	(  r0 * 	(  Q0 * TX0 )
 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = TX0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 * x2 )
 + 	(  	(  	(  	(  -4.00000000000000000e+00 * 	(  r0 * Q0 )
 )
 + 	(  6.00000000000000000e+00 * 	(  Q0 * TX0 )
 )
 )
 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  2.00000000000000000e+00 * 	(  Q0 * ({
	double  tmppowvar = x2 ;

	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  	(  	(  Q0 * TX0 )
 + 	(  Q0 * x2 )
 )
 * ({
	double  tmppowvar = z1 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 )
 )
 )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 + 	(  	(  	(  b0 * 	(  r0 * 	log ( 	(  TX0 + x2 )
 )
 )
 )
 - 	(  b0 * 	(  r0 * 	log ( 	(  TX0 + x1 )
 )
 )
 )
 )
 + 0.00000000000000000e+00 )
 )
 * DT )
 )
 )
 )
 )
 ;

	double  z2 = 	(  	(  	(  -1.00000000000000000e+00 * z0 )
 + 	(  2.00000000000000000e+00 * z1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvz + 	(  -1.00000000000000000e+00 * iBz )
 )
 )
 )
 )
 )
 ;

	double  newvx = 	(  	(  x2 - x1 )
 / DT )
 ;

	double  newvy = 	(  	(  y2 - y1 )
 / DT )
 ;

	double  newvz = 	(  	(  z2 - z1 )
 / DT )
 ;

	double  newxx = 	(  x2 - XO )
 ;

	double  newxy = 	(  y2 - YO )
 ;

	double  newxz = 	(  	(  z2 + zmid )
 - ZO )
 ;

((local_particle_head)[0] = newxx);
((local_particle_head)[1] = newxy);
((local_particle_head)[2] = newxz);
((local_particle_head)[3] = newvx);
((local_particle_head)[4] = newvy);
((local_particle_head)[5] = newvz);
}{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

	if (  	(  cid < load0 )
  ){  
		((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
] = (local_particle_head)[stmpg1]);

	}else{
		0;

	 }

}
}}
0;
}	__syncthreads (  )
;

	}else{
		0;

	 }

	if (  	(  load0 != new_load )
  ){  
		((xyzw)[	(  4 * 	(  	(  __idy * numgrid )
 + allgid )
 )
] = new_load);

	}else{
		0;

	 }

}
}}

#ifdef IDX_LOCAL_XLEN
#undef IDX_LOCAL_XLEN 
#endif
#define IDX_LOCAL_XLEN 32
__global__ void  cuda_slab_midp_nr_Bfield (double *  inoutput ,int *  xyzw ,double *  cu_cache ,int *  cu_xyzw ,int *  xoffset ,int *  yoffset ,int *  zoffset ,double *  fieldE ,double *  fieldB ,double *  fieldB1 ,double *  fieldE1 ,double *  FoutJ ,long  XLEN ,long  YLEN ,long  ZLEN ,int  ovlp ,long  numvec ,int  num_ele ,long  grid_cache_len ,long  cu_cache_length ,double  DELTA_X ,double  DELTA_Y ,double  DELTA_Z ,double  Mass0 ,double  Charge0 ,double  Deltat ,double  Tori_X0 ,double  r0 ,double  MIN_R0 ,double  Q0 ,double  b0 ,double  zmid ){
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

	long  numgrid = 	(  XLEN * 	(  YLEN * ZLEN )
 )
 ;

	long  numallgrid = 	(  	(  XLEN + 	(  ovlp + ovlp )
 )
 * 	(  	(  YLEN + 	(  ovlp + ovlp )
 )
 * 	(  ZLEN + 	(  ovlp + ovlp )
 )
 )
 )
 ;

	long  blk_len = 	(  numallgrid * num_ele )
 ;

	long  blk_len_x = 	(  XLEN + 	(  ovlp + ovlp )
 )
 ;

	long  blk_len_y = 	(  YLEN + 	(  ovlp + ovlp )
 )
 ;

	long  blk_len_z = 	(  ZLEN + 	(  ovlp + ovlp )
 )
 ;

	long  numgrid_cu = 	(  numgrid * numvec )
 ;

	long  grid_base_offset = 	(  __idy * 	(  numgrid * 	(  grid_cache_len * 6 )
 )
 )
 ;

	int  cu_load = (cu_xyzw)[	(  4 * __idy )
] ;

	int  call_sort = 1 ;

	int  cr_allgid = 0 ;

	int  use_local_particle_position = 1 ;

	int  mdx ;

	int  mdy ;

	int  mdz ;

	__shared__ double   shE0  [375];
	__shared__ double   shB0  [375];
	__shared__ double   shB1  [375];
	__shared__ double   shE1  [375];
{
	long  l1 ;

	for ((l1 = 0) ; 	(  l1 < cu_load )
 ; (l1 = 	(  l1 + 1 )
))
	{
	long  load0 = 1 ;

	long  new_load = load0 ;

	const long  global_idy_tmp = __idy ;

(use_local_particle_position = 1);
	if (  load0  ){  
			double  TX0 = Tori_X0 ;

	long  i_idy = __idy ;

	double  XO = (xoffset)[i_idy] ;

	double  YO = (yoffset)[i_idy] ;

	double  ZO = (zoffset)[i_idy] ;

	double  Midx = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[0] )
):(mdx)) ;

	double  Midy = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[1] )
):(mdy)) ;

	double  Midz = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[2] )
):(mdz)) ;

	if (  	(  Midx < 0 )
  ){  
		(Midx = 0);

	}else{
		0;

	 }

	if (  	(  Midy < 0 )
  ){  
		(Midy = 0);

	}else{
		0;

	 }

	if (  	(  Midz < 0 )
  ){  
		(Midz = 0);

	}else{
		0;

	 }

	if (  	(  Midx > 	(  XLEN - 1 )
 )
  ){  
		(Midx = 	(  XLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midy > 	(  YLEN - 1 )
 )
  ){  
		(Midy = 	(  YLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midz > 	(  ZLEN - 1 )
 )
  ){  
		(Midz = 	(  ZLEN - 1 )
);

	}else{
		0;

	 }

	int  iMidx = Midx ;

	int  iMidy = Midy ;

	int  iMidz = Midz ;

	int  Bidx = 	(  Midx - 1 )
 ;

	int  Bidy = 	(  Midy - 1 )
 ;

	int  Bidz = 	(  Midz - 1 )
 ;

	int  bBidx = 	(  Midx - 2 )
 ;

	int  bBidy = 	(  Midy - 2 )
 ;

	int  bBidz = 	(  Midz - 2 )
 ;

	double  QE_MASS = 	(  Charge0 / Mass0 )
 ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  MYGEN1193 = 0 ;

	for (0 ; 	(  MYGEN1193 < 	(  3 * 5 )
 )
 ; (MYGEN1193 = 	(  MYGEN1193 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1193 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE1 + total_idx )
)[ridx] = (	(  fieldE1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1195 = 0 ;

	for (0 ; 	(  MYGEN1195 < 	(  3 * 5 )
 )
 ; (MYGEN1195 = 	(  MYGEN1195 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1195 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE0 + total_idx )
)[ridx] = (	(  fieldE + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1197 = 0 ;

	for (0 ; 	(  MYGEN1197 < 	(  3 * 5 )
 )
 ; (MYGEN1197 = 	(  MYGEN1197 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1197 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB0 + total_idx )
)[ridx] = (	(  fieldB + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1199 = 0 ;

	for (0 ; 	(  MYGEN1199 < 	(  3 * 5 )
 )
 ; (MYGEN1199 = 	(  MYGEN1199 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1199 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB1 + total_idx )
)[ridx] = (	(  fieldB1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;
{
	int  g_inner ;

	for ((g_inner = 0) ; 	(  g_inner < load0 )
 ; (g_inner = 	(  g_inner + __xlen )
))
	{
	double  simd_mask = 1 ;

	int  g = 	(  g_inner + __idx )
 ;

	int  _gen_long_for_opt_loop_already_idx_0 = 	(  g >= load0 )
 ;

	double   local_particle_head  [6];
{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

((local_particle_head)[stmpg1] = ((	(  cid < load0 )
)?((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
]):((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  g_inner * 6 )
 )
])));
}
}	double  xx1 = (local_particle_head)[0] ;

	double  xy1 = (local_particle_head)[1] ;

	double  xz1 = (local_particle_head)[2] ;

	double  vx0 = (local_particle_head)[3] ;

	double  vy0 = (local_particle_head)[4] ;

	double  vz0 = (local_particle_head)[5] ;

(xx1 = 	(  xx1 + -5.00000000000000000e-01 )
);
(xy1 = 	(  xy1 + -5.00000000000000000e-01 )
);
(xz1 = 	(  xz1 + -5.00000000000000000e-01 )
);
	double  rx = 	(  xx1 - Midx )
 ;

	double  ry = 	(  xy1 - Midy )
 ;

	double  rz = 	(  xz1 - Midz )
 ;

	double  xx0 = 	(  xx1 - 	(  Deltat * vx0 )
 )
 ;

	double  xy0 = 	(  xy1 - 	(  Deltat * vy0 )
 )
 ;

	double  xz0 = 	(  xz1 - 	(  Deltat * vz0 )
 )
 ;

	double  Midx0 = 	floor ( xx0 )
 ;

	double  Midx1 = 	floor ( xx1 )
 ;

	double  Midy0 = 	floor ( xy0 )
 ;

	double  Midy1 = 	floor ( xy1 )
 ;

	double  Midz0 = 	floor ( xz0 )
 ;

	double  Midz1 = 	floor ( xz1 )
 ;

	double  rx0 = 	(  xx0 - Midx0 )
 ;

	double  rx1 = 	(  xx1 - Midx1 )
 ;

	double  ry0 = 	(  xy0 - Midy0 )
 ;

	double  ry1 = 	(  xy1 - Midy1 )
 ;

	double  rz0 = 	(  xz0 - Midz0 )
 ;

	double  rz1 = 	(  xz1 - Midz1 )
 ;

	double  dixx0 = 	(  Midx0 - Midx )
 ;

	double  dixx1 = 	(  Midx1 - Midx )
 ;

	double  dixy0 = 	(  Midy0 - Midy )
 ;

	double  dixy1 = 	(  Midy1 - Midy )
 ;

	double  dixz0 = 	(  Midz0 - Midz )
 ;

	double  dixz1 = 	(  Midz1 - Midz )
 ;

	double   f0_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x0)[i] = 0);
}
}((f0_x0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[0] = 	(  	(  (f0_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 )
);
((f0_x0)[1] = 	(  	(  (f0_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x0)[2] = 	(  	(  (f0_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[3] = 	(  	(  (f0_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[4] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  (f0_x0)[4] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x0)[i] = 0);
}
}((f1_x0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
);
((f1_x0)[0] = 	(  	(  (f1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
);
((f1_x0)[1] = 	(  	(  (f1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  5.00000000000000000e-01 * rx0 )
);
((f1_x0)[2] = 	(  	(  (f1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  (f1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   if1_x0  [5];
((if1_x0)[0] = 1);
((if1_x0)[1] = 1);
((if1_x0)[3] = 0);
((if1_x0)[4] = 0);
((if1_x0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x0)[0] = 	(  	(  (if1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x0)[1] = 	(  	(  (if1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x0)[2] = 	(  	(  (if1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  (if1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f0_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y0)[i] = 0);
}
}((f0_y0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[0] = 	(  	(  (f0_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 )
);
((f0_y0)[1] = 	(  	(  (f0_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y0)[2] = 	(  	(  (f0_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[3] = 	(  	(  (f0_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[4] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  (f0_y0)[4] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y0)[i] = 0);
}
}((f1_y0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
);
((f1_y0)[0] = 	(  	(  (f1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
);
((f1_y0)[1] = 	(  	(  (f1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  5.00000000000000000e-01 * ry0 )
);
((f1_y0)[2] = 	(  	(  (f1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  (f1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   if1_y0  [5];
((if1_y0)[0] = 1);
((if1_y0)[1] = 1);
((if1_y0)[3] = 0);
((if1_y0)[4] = 0);
((if1_y0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y0)[0] = 	(  	(  (if1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y0)[1] = 	(  	(  (if1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y0)[2] = 	(  	(  (if1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  (if1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f0_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z0)[i] = 0);
}
}((f0_z0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[0] = 	(  	(  (f0_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 )
);
((f0_z0)[1] = 	(  	(  (f0_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z0)[2] = 	(  	(  (f0_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[3] = 	(  	(  (f0_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[4] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  (f0_z0)[4] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z0)[i] = 0);
}
}((f1_z0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
);
((f1_z0)[0] = 	(  	(  (f1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
);
((f1_z0)[1] = 	(  	(  (f1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  5.00000000000000000e-01 * rz0 )
);
((f1_z0)[2] = 	(  	(  (f1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  (f1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   if1_z0  [5];
((if1_z0)[0] = 1);
((if1_z0)[1] = 1);
((if1_z0)[3] = 0);
((if1_z0)[4] = 0);
((if1_z0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z0)[0] = 	(  	(  (if1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z0)[1] = 	(  	(  (if1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z0)[2] = 	(  	(  (if1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  (if1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f0_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x1)[i] = 0);
}
}((f0_x1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[0] = 	(  	(  (f0_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 )
);
((f0_x1)[1] = 	(  	(  (f0_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x1)[2] = 	(  	(  (f0_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[3] = 	(  	(  (f0_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[4] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  (f0_x1)[4] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x1)[i] = 0);
}
}((f1_x1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((f1_x1)[0] = 	(  	(  (f1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((f1_x1)[1] = 	(  	(  (f1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  5.00000000000000000e-01 * rx1 )
);
((f1_x1)[2] = 	(  	(  (f1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  (f1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   if1_x1  [5];
((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_x1)[3] = 0);
((if1_x1)[4] = 0);
((if1_x1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x1)[0] = 	(  	(  (if1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x1)[1] = 	(  	(  (if1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x1)[2] = 	(  	(  (if1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  (if1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f0_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y1)[i] = 0);
}
}((f0_y1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[0] = 	(  	(  (f0_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 )
);
((f0_y1)[1] = 	(  	(  (f0_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y1)[2] = 	(  	(  (f0_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[3] = 	(  	(  (f0_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[4] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  (f0_y1)[4] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y1)[i] = 0);
}
}((f1_y1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((f1_y1)[0] = 	(  	(  (f1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((f1_y1)[1] = 	(  	(  (f1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  5.00000000000000000e-01 * ry1 )
);
((f1_y1)[2] = 	(  	(  (f1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  (f1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   if1_y1  [5];
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_y1)[3] = 0);
((if1_y1)[4] = 0);
((if1_y1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y1)[0] = 	(  	(  (if1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y1)[1] = 	(  	(  (if1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y1)[2] = 	(  	(  (if1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  (if1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f0_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z1)[i] = 0);
}
}((f0_z1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[0] = 	(  	(  (f0_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 )
);
((f0_z1)[1] = 	(  	(  (f0_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z1)[2] = 	(  	(  (f0_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[3] = 	(  	(  (f0_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[4] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  (f0_z1)[4] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   f1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z1)[i] = 0);
}
}((f1_z1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((f1_z1)[0] = 	(  	(  (f1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((f1_z1)[1] = 	(  	(  (f1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  5.00000000000000000e-01 * rz1 )
);
((f1_z1)[2] = 	(  	(  (f1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  (f1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   if1_z1  [5];
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((if1_z1)[3] = 0);
((if1_z1)[4] = 0);
((if1_z1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z1)[0] = 	(  	(  (if1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z1)[1] = 	(  	(  (if1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z1)[2] = 	(  	(  (if1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  (if1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double  AllEx = 0 ;

	double  AllEy = 0 ;

	double  AllEz = 0 ;

{
	long  idz ;

	for ((idz = 0) ; 	(  idz < 5 )
 ; (idz = 	(  idz + 1 )
))
	{
{
	long  idy ;

	for ((idy = 0) ; 	(  idy < 5 )
 ; (idy = 	(  idy + 1 )
))
	{
{
	long  idx ;

	for ((idx = 0) ; 	(  idx < 4 )
 ; (idx = 	(  idx + 1 )
))
	{
(AllEx = 	(  AllEx + 	(  	(  (shE0)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_x1)[idx] * 	(  (f0_y1)[idy] * (f0_z1)[idz] )
 )
 )
 )
);
(AllEy = 	(  AllEy + 	(  	(  (shE0)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_y1)[idx] * 	(  (f0_z1)[idy] * (f0_x1)[idz] )
 )
 )
 )
);
(AllEz = 	(  AllEz + 	(  	(  (shE0)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_z1)[idx] * 	(  (f0_x1)[idy] * (f0_y1)[idz] )
 )
 )
 )
);
}
}}
}}
}	double  allincfvx ;

	double  allincfvy ;

	double  allincfvz ;

(allincfvx = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEx )
 )
);
(allincfvy = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEy )
 )
);
(allincfvz = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEz )
 )
);
	double  DT = Deltat ;

{
	double  x0 ;

(x0 = 	(  xx0 + XO )
);
	double  y0 = 	(  xy0 + YO )
 ;

	double  z0 = 	(  	(  xz0 + ZO )
 - zmid )
 ;

	double  x1 = 	(  xx1 + XO )
 ;

	double  y1 = 	(  xy1 + YO )
 ;

	double  z1 = 	(  	(  xz1 + ZO )
 - zmid )
 ;

	double  mzero = 0.00000000000000000e+00 ;

	double  iBx = 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z0)[xyzz] * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 + mzero )
 ;

	double  x2 = 	(  	(  	(  -1.00000000000000000e+00 * x0 )
 + 	(  2.00000000000000000e+00 * x1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvx + 	(  -1.00000000000000000e+00 * iBx )
 )
 )
 )
 )
 )
 ;

	double  rx2 = 	(  	(  x2 - XO )
 - 	floor ( 	(  x2 - XO )
 )
 )
 ;

	double  dixx2 = 	(  	floor ( 	(  x2 - XO )
 )
 - Midx )
 ;

	double   f0_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x2)[i] = 0);
}
}((f0_x2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[0] = 	(  	(  (f0_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 )
);
((f0_x2)[1] = 	(  	(  (f0_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x2)[2] = 	(  	(  (f0_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[3] = 	(  	(  (f0_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[4] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  (f0_x2)[4] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   f1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x2)[i] = 0);
}
}((f1_x2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
((f1_x2)[0] = 	(  	(  (f1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
);
((f1_x2)[1] = 	(  	(  (f1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  5.00000000000000000e-01 * rx2 )
);
((f1_x2)[2] = 	(  	(  (f1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  (f1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   if1_x2  [5];
((if1_x2)[0] = 1);
((if1_x2)[1] = 1);
((if1_x2)[3] = 0);
((if1_x2)[4] = 0);
((if1_x2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x2)[0] = 	(  	(  (if1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x2)[1] = 	(  	(  (if1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x2)[2] = 	(  	(  (if1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  (if1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double  iBy = 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  0.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x1)[xyzx] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z1)[xyzz] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 ;

	double  y2 = 	(  	(  	(  -1.00000000000000000e+00 * y0 )
 + 	(  2.00000000000000000e+00 * y1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvy + 	(  -1.00000000000000000e+00 * iBy )
 )
 )
 )
 )
 )
 ;

	double  ry2 = 	(  	(  y2 - YO )
 - 	floor ( 	(  y2 - YO )
 )
 )
 ;

	double  dixy2 = 	(  	floor ( 	(  y2 - YO )
 )
 - Midy )
 ;

	double   f0_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y2)[i] = 0);
}
}((f0_y2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[0] = 	(  	(  (f0_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 )
);
((f0_y2)[1] = 	(  	(  (f0_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y2)[2] = 	(  	(  (f0_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[3] = 	(  	(  (f0_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[4] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  (f0_y2)[4] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   f1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y2)[i] = 0);
}
}((f1_y2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
((f1_y2)[0] = 	(  	(  (f1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
);
((f1_y2)[1] = 	(  	(  (f1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  5.00000000000000000e-01 * ry2 )
);
((f1_y2)[2] = 	(  	(  (f1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  (f1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   if1_y2  [5];
((if1_y2)[0] = 1);
((if1_y2)[1] = 1);
((if1_y2)[3] = 0);
((if1_y2)[4] = 0);
((if1_y2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y2)[0] = 	(  	(  (if1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y2)[1] = 	(  	(  (if1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y2)[2] = 	(  	(  (if1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  (if1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double  iBz = 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x2)[xyzx] * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 ;

	double  z2 = 	(  	(  	(  -1.00000000000000000e+00 * z0 )
 + 	(  2.00000000000000000e+00 * z1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvz + 	(  -1.00000000000000000e+00 * iBz )
 )
 )
 )
 )
 )
 ;

	double  rz2 = 	(  	(  z2 - 	(  ZO - zmid )
 )
 - 	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 )
 ;

	double  dixz2 = 	(  	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 - Midz )
 ;

	double   f0_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z2)[i] = 0);
}
}((f0_z2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[0] = 	(  	(  (f0_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 )
);
((f0_z2)[1] = 	(  	(  (f0_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z2)[2] = 	(  	(  (f0_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[3] = 	(  	(  (f0_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[4] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  (f0_z2)[4] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   f1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z2)[i] = 0);
}
}((f1_z2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
((f1_z2)[0] = 	(  	(  (f1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
);
((f1_z2)[1] = 	(  	(  (f1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  5.00000000000000000e-01 * rz2 )
);
((f1_z2)[2] = 	(  	(  (f1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  (f1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   if1_z2  [5];
((if1_z2)[0] = 1);
((if1_z2)[1] = 1);
((if1_z2)[3] = 0);
((if1_z2)[4] = 0);
((if1_z2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z2)[0] = 	(  	(  (if1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z2)[1] = 	(  	(  (if1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z2)[2] = 	(  	(  (if1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  (if1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double  newvx = 	(  	(  x2 - x1 )
 / DT )
 ;

	double  newvy = 	(  	(  y2 - y1 )
 / DT )
 ;

	double  newvz = 	(  	(  z2 - z1 )
 / DT )
 ;

	double  newxx = 	(  x2 - XO )
 ;

	double  newxy = 	(  y2 - YO )
 ;

	double  newxz = 	(  	(  z2 + zmid )
 - ZO )
 ;

(newxx = 	(  newxx + 5.00000000000000000e-01 )
);
(newxy = 	(  newxy + 5.00000000000000000e-01 )
);
(newxz = 	(  newxz + 5.00000000000000000e-01 )
);
((local_particle_head)[0] = newxx);
((local_particle_head)[1] = newxy);
((local_particle_head)[2] = newxz);
((local_particle_head)[3] = newvx);
((local_particle_head)[4] = newvy);
((local_particle_head)[5] = newvz);
}{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

	if (  	(  cid < load0 )
  ){  
		((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
] = (local_particle_head)[stmpg1]);

	}else{
		0;

	 }

}
}}
0;
}	__syncthreads (  )
;

	}else{
		0;

	 }

}
}{
	long  allgid ;

	for ((allgid = 0) ; 	(  allgid < numgrid )
 ; (allgid = 	(  allgid + 1 )
))
	{
	int  new_load_tmp = (xyzw)[	(  4 * 	(  	(  __idy * numgrid )
 + allgid )
 )
] ;

	long  c_gid = allgid ;

(cr_allgid = allgid);
(use_local_particle_position = 0);
(mdx = 	(  c_gid % XLEN )
);
(mdy = 	(  	(  c_gid / XLEN )
 % YLEN )
);
(mdz = 	(  c_gid / 	(  XLEN * YLEN )
 )
);
	int  load0 = new_load_tmp ;

	int  new_load = new_load_tmp ;

	const long  global_idy_tmp = __idy ;

	if (  load0  ){  
			double  TX0 = Tori_X0 ;

	long  i_idy = __idy ;

	double  XO = (xoffset)[i_idy] ;

	double  YO = (yoffset)[i_idy] ;

	double  ZO = (zoffset)[i_idy] ;

	double  Midx = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[0] )
):(mdx)) ;

	double  Midy = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[1] )
):(mdy)) ;

	double  Midz = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[2] )
):(mdz)) ;

	if (  	(  Midx < 0 )
  ){  
		(Midx = 0);

	}else{
		0;

	 }

	if (  	(  Midy < 0 )
  ){  
		(Midy = 0);

	}else{
		0;

	 }

	if (  	(  Midz < 0 )
  ){  
		(Midz = 0);

	}else{
		0;

	 }

	if (  	(  Midx > 	(  XLEN - 1 )
 )
  ){  
		(Midx = 	(  XLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midy > 	(  YLEN - 1 )
 )
  ){  
		(Midy = 	(  YLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midz > 	(  ZLEN - 1 )
 )
  ){  
		(Midz = 	(  ZLEN - 1 )
);

	}else{
		0;

	 }

	int  iMidx = Midx ;

	int  iMidy = Midy ;

	int  iMidz = Midz ;

	int  Bidx = 	(  Midx - 1 )
 ;

	int  Bidy = 	(  Midy - 1 )
 ;

	int  Bidz = 	(  Midz - 1 )
 ;

	int  bBidx = 	(  Midx - 2 )
 ;

	int  bBidy = 	(  Midy - 2 )
 ;

	int  bBidz = 	(  Midz - 2 )
 ;

	double  QE_MASS = 	(  Charge0 / Mass0 )
 ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  MYGEN1201 = 0 ;

	for (0 ; 	(  MYGEN1201 < 	(  3 * 5 )
 )
 ; (MYGEN1201 = 	(  MYGEN1201 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1201 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE1 + total_idx )
)[ridx] = (	(  fieldE1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1203 = 0 ;

	for (0 ; 	(  MYGEN1203 < 	(  3 * 5 )
 )
 ; (MYGEN1203 = 	(  MYGEN1203 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1203 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE0 + total_idx )
)[ridx] = (	(  fieldE + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1205 = 0 ;

	for (0 ; 	(  MYGEN1205 < 	(  3 * 5 )
 )
 ; (MYGEN1205 = 	(  MYGEN1205 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1205 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB0 + total_idx )
)[ridx] = (	(  fieldB + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1207 = 0 ;

	for (0 ; 	(  MYGEN1207 < 	(  3 * 5 )
 )
 ; (MYGEN1207 = 	(  MYGEN1207 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1207 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB1 + total_idx )
)[ridx] = (	(  fieldB1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;
{
	int  g_inner ;

	for ((g_inner = 0) ; 	(  g_inner < load0 )
 ; (g_inner = 	(  g_inner + __xlen )
))
	{
	double  simd_mask = 1 ;

	int  g = 	(  g_inner + __idx )
 ;

	int  _gen_long_for_opt_loop_already_idx_0 = 	(  g >= load0 )
 ;

	double   local_particle_head  [6];
{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

((local_particle_head)[stmpg1] = ((	(  cid < load0 )
)?((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
]):((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  g_inner * 6 )
 )
])));
}
}	double  xx1 = (local_particle_head)[0] ;

	double  xy1 = (local_particle_head)[1] ;

	double  xz1 = (local_particle_head)[2] ;

	double  vx0 = (local_particle_head)[3] ;

	double  vy0 = (local_particle_head)[4] ;

	double  vz0 = (local_particle_head)[5] ;

(xx1 = 	(  xx1 + -5.00000000000000000e-01 )
);
(xy1 = 	(  xy1 + -5.00000000000000000e-01 )
);
(xz1 = 	(  xz1 + -5.00000000000000000e-01 )
);
	double  rx = 	(  xx1 - Midx )
 ;

	double  ry = 	(  xy1 - Midy )
 ;

	double  rz = 	(  xz1 - Midz )
 ;

	double  xx0 = 	(  xx1 - 	(  Deltat * vx0 )
 )
 ;

	double  xy0 = 	(  xy1 - 	(  Deltat * vy0 )
 )
 ;

	double  xz0 = 	(  xz1 - 	(  Deltat * vz0 )
 )
 ;

	double  Midx0 = 	floor ( xx0 )
 ;

	double  Midx1 = 	floor ( xx1 )
 ;

	double  Midy0 = 	floor ( xy0 )
 ;

	double  Midy1 = 	floor ( xy1 )
 ;

	double  Midz0 = 	floor ( xz0 )
 ;

	double  Midz1 = 	floor ( xz1 )
 ;

	double  rx0 = 	(  xx0 - Midx0 )
 ;

	double  rx1 = 	(  xx1 - Midx1 )
 ;

	double  ry0 = 	(  xy0 - Midy0 )
 ;

	double  ry1 = 	(  xy1 - Midy1 )
 ;

	double  rz0 = 	(  xz0 - Midz0 )
 ;

	double  rz1 = 	(  xz1 - Midz1 )
 ;

	double  dixx0 = 	(  Midx0 - Midx )
 ;

	double  dixx1 = 	(  Midx1 - Midx )
 ;

	double  dixy0 = 	(  Midy0 - Midy )
 ;

	double  dixy1 = 	(  Midy1 - Midy )
 ;

	double  dixz0 = 	(  Midz0 - Midz )
 ;

	double  dixz1 = 	(  Midz1 - Midz )
 ;

	double   f0_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x0)[i] = 0);
}
}((f0_x0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[0] = 	(  	(  (f0_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 )
);
((f0_x0)[1] = 	(  	(  (f0_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x0)[2] = 	(  	(  (f0_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[3] = 	(  	(  (f0_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[4] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  (f0_x0)[4] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x0)[i] = 0);
}
}((f1_x0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
);
((f1_x0)[0] = 	(  	(  (f1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
);
((f1_x0)[1] = 	(  	(  (f1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  5.00000000000000000e-01 * rx0 )
);
((f1_x0)[2] = 	(  	(  (f1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  (f1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   if1_x0  [5];
((if1_x0)[0] = 1);
((if1_x0)[1] = 1);
((if1_x0)[3] = 0);
((if1_x0)[4] = 0);
((if1_x0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x0)[0] = 	(  	(  (if1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x0)[1] = 	(  	(  (if1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x0)[2] = 	(  	(  (if1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  (if1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f0_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y0)[i] = 0);
}
}((f0_y0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[0] = 	(  	(  (f0_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 )
);
((f0_y0)[1] = 	(  	(  (f0_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y0)[2] = 	(  	(  (f0_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[3] = 	(  	(  (f0_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[4] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  (f0_y0)[4] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y0)[i] = 0);
}
}((f1_y0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
);
((f1_y0)[0] = 	(  	(  (f1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
);
((f1_y0)[1] = 	(  	(  (f1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  5.00000000000000000e-01 * ry0 )
);
((f1_y0)[2] = 	(  	(  (f1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  (f1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   if1_y0  [5];
((if1_y0)[0] = 1);
((if1_y0)[1] = 1);
((if1_y0)[3] = 0);
((if1_y0)[4] = 0);
((if1_y0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y0)[0] = 	(  	(  (if1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y0)[1] = 	(  	(  (if1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y0)[2] = 	(  	(  (if1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  (if1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f0_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z0)[i] = 0);
}
}((f0_z0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[0] = 	(  	(  (f0_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 )
);
((f0_z0)[1] = 	(  	(  (f0_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z0)[2] = 	(  	(  (f0_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[3] = 	(  	(  (f0_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[4] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  (f0_z0)[4] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z0)[i] = 0);
}
}((f1_z0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
);
((f1_z0)[0] = 	(  	(  (f1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
);
((f1_z0)[1] = 	(  	(  (f1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  5.00000000000000000e-01 * rz0 )
);
((f1_z0)[2] = 	(  	(  (f1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  (f1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   if1_z0  [5];
((if1_z0)[0] = 1);
((if1_z0)[1] = 1);
((if1_z0)[3] = 0);
((if1_z0)[4] = 0);
((if1_z0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z0)[0] = 	(  	(  (if1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z0)[1] = 	(  	(  (if1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z0)[2] = 	(  	(  (if1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  (if1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f0_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x1)[i] = 0);
}
}((f0_x1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[0] = 	(  	(  (f0_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 )
);
((f0_x1)[1] = 	(  	(  (f0_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x1)[2] = 	(  	(  (f0_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[3] = 	(  	(  (f0_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[4] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  (f0_x1)[4] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x1)[i] = 0);
}
}((f1_x1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((f1_x1)[0] = 	(  	(  (f1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((f1_x1)[1] = 	(  	(  (f1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  5.00000000000000000e-01 * rx1 )
);
((f1_x1)[2] = 	(  	(  (f1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  (f1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   if1_x1  [5];
((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_x1)[3] = 0);
((if1_x1)[4] = 0);
((if1_x1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x1)[0] = 	(  	(  (if1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x1)[1] = 	(  	(  (if1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x1)[2] = 	(  	(  (if1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  (if1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f0_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y1)[i] = 0);
}
}((f0_y1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[0] = 	(  	(  (f0_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 )
);
((f0_y1)[1] = 	(  	(  (f0_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y1)[2] = 	(  	(  (f0_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[3] = 	(  	(  (f0_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[4] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  (f0_y1)[4] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y1)[i] = 0);
}
}((f1_y1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((f1_y1)[0] = 	(  	(  (f1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((f1_y1)[1] = 	(  	(  (f1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  5.00000000000000000e-01 * ry1 )
);
((f1_y1)[2] = 	(  	(  (f1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  (f1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   if1_y1  [5];
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_y1)[3] = 0);
((if1_y1)[4] = 0);
((if1_y1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y1)[0] = 	(  	(  (if1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y1)[1] = 	(  	(  (if1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y1)[2] = 	(  	(  (if1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  (if1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f0_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z1)[i] = 0);
}
}((f0_z1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[0] = 	(  	(  (f0_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 )
);
((f0_z1)[1] = 	(  	(  (f0_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z1)[2] = 	(  	(  (f0_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[3] = 	(  	(  (f0_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[4] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  (f0_z1)[4] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   f1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z1)[i] = 0);
}
}((f1_z1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((f1_z1)[0] = 	(  	(  (f1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((f1_z1)[1] = 	(  	(  (f1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  5.00000000000000000e-01 * rz1 )
);
((f1_z1)[2] = 	(  	(  (f1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  (f1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   if1_z1  [5];
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((if1_z1)[3] = 0);
((if1_z1)[4] = 0);
((if1_z1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z1)[0] = 	(  	(  (if1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z1)[1] = 	(  	(  (if1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z1)[2] = 	(  	(  (if1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  (if1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double  AllEx = 0 ;

	double  AllEy = 0 ;

	double  AllEz = 0 ;

{
	long  idz ;

	for ((idz = 0) ; 	(  idz < 5 )
 ; (idz = 	(  idz + 1 )
))
	{
{
	long  idy ;

	for ((idy = 0) ; 	(  idy < 5 )
 ; (idy = 	(  idy + 1 )
))
	{
{
	long  idx ;

	for ((idx = 0) ; 	(  idx < 4 )
 ; (idx = 	(  idx + 1 )
))
	{
(AllEx = 	(  AllEx + 	(  	(  (shE0)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_x1)[idx] * 	(  (f0_y1)[idy] * (f0_z1)[idz] )
 )
 )
 )
);
(AllEy = 	(  AllEy + 	(  	(  (shE0)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_y1)[idx] * 	(  (f0_z1)[idy] * (f0_x1)[idz] )
 )
 )
 )
);
(AllEz = 	(  AllEz + 	(  	(  (shE0)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_z1)[idx] * 	(  (f0_x1)[idy] * (f0_y1)[idz] )
 )
 )
 )
);
}
}}
}}
}	double  allincfvx ;

	double  allincfvy ;

	double  allincfvz ;

(allincfvx = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEx )
 )
);
(allincfvy = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEy )
 )
);
(allincfvz = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEz )
 )
);
	double  DT = Deltat ;

{
	double  x0 ;

(x0 = 	(  xx0 + XO )
);
	double  y0 = 	(  xy0 + YO )
 ;

	double  z0 = 	(  	(  xz0 + ZO )
 - zmid )
 ;

	double  x1 = 	(  xx1 + XO )
 ;

	double  y1 = 	(  xy1 + YO )
 ;

	double  z1 = 	(  	(  xz1 + ZO )
 - zmid )
 ;

	double  mzero = 0.00000000000000000e+00 ;

	double  iBx = 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z0)[xyzz] * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 + mzero )
 ;

	double  x2 = 	(  	(  	(  -1.00000000000000000e+00 * x0 )
 + 	(  2.00000000000000000e+00 * x1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvx + 	(  -1.00000000000000000e+00 * iBx )
 )
 )
 )
 )
 )
 ;

	double  rx2 = 	(  	(  x2 - XO )
 - 	floor ( 	(  x2 - XO )
 )
 )
 ;

	double  dixx2 = 	(  	floor ( 	(  x2 - XO )
 )
 - Midx )
 ;

	double   f0_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x2)[i] = 0);
}
}((f0_x2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[0] = 	(  	(  (f0_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 )
);
((f0_x2)[1] = 	(  	(  (f0_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x2)[2] = 	(  	(  (f0_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[3] = 	(  	(  (f0_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[4] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  (f0_x2)[4] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   f1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x2)[i] = 0);
}
}((f1_x2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
((f1_x2)[0] = 	(  	(  (f1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
);
((f1_x2)[1] = 	(  	(  (f1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  5.00000000000000000e-01 * rx2 )
);
((f1_x2)[2] = 	(  	(  (f1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  (f1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   if1_x2  [5];
((if1_x2)[0] = 1);
((if1_x2)[1] = 1);
((if1_x2)[3] = 0);
((if1_x2)[4] = 0);
((if1_x2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x2)[0] = 	(  	(  (if1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x2)[1] = 	(  	(  (if1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x2)[2] = 	(  	(  (if1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  (if1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double  iBy = 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  0.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x1)[xyzx] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z1)[xyzz] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 ;

	double  y2 = 	(  	(  	(  -1.00000000000000000e+00 * y0 )
 + 	(  2.00000000000000000e+00 * y1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvy + 	(  -1.00000000000000000e+00 * iBy )
 )
 )
 )
 )
 )
 ;

	double  ry2 = 	(  	(  y2 - YO )
 - 	floor ( 	(  y2 - YO )
 )
 )
 ;

	double  dixy2 = 	(  	floor ( 	(  y2 - YO )
 )
 - Midy )
 ;

	double   f0_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y2)[i] = 0);
}
}((f0_y2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[0] = 	(  	(  (f0_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 )
);
((f0_y2)[1] = 	(  	(  (f0_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y2)[2] = 	(  	(  (f0_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[3] = 	(  	(  (f0_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[4] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  (f0_y2)[4] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   f1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y2)[i] = 0);
}
}((f1_y2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
((f1_y2)[0] = 	(  	(  (f1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
);
((f1_y2)[1] = 	(  	(  (f1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  5.00000000000000000e-01 * ry2 )
);
((f1_y2)[2] = 	(  	(  (f1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  (f1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   if1_y2  [5];
((if1_y2)[0] = 1);
((if1_y2)[1] = 1);
((if1_y2)[3] = 0);
((if1_y2)[4] = 0);
((if1_y2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y2)[0] = 	(  	(  (if1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y2)[1] = 	(  	(  (if1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y2)[2] = 	(  	(  (if1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  (if1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double  iBz = 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x2)[xyzx] * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 ;

	double  z2 = 	(  	(  	(  -1.00000000000000000e+00 * z0 )
 + 	(  2.00000000000000000e+00 * z1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvz + 	(  -1.00000000000000000e+00 * iBz )
 )
 )
 )
 )
 )
 ;

	double  rz2 = 	(  	(  z2 - 	(  ZO - zmid )
 )
 - 	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 )
 ;

	double  dixz2 = 	(  	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 - Midz )
 ;

	double   f0_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z2)[i] = 0);
}
}((f0_z2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[0] = 	(  	(  (f0_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 )
);
((f0_z2)[1] = 	(  	(  (f0_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z2)[2] = 	(  	(  (f0_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[3] = 	(  	(  (f0_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[4] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  (f0_z2)[4] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   f1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z2)[i] = 0);
}
}((f1_z2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
((f1_z2)[0] = 	(  	(  (f1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
);
((f1_z2)[1] = 	(  	(  (f1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  5.00000000000000000e-01 * rz2 )
);
((f1_z2)[2] = 	(  	(  (f1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  (f1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   if1_z2  [5];
((if1_z2)[0] = 1);
((if1_z2)[1] = 1);
((if1_z2)[3] = 0);
((if1_z2)[4] = 0);
((if1_z2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z2)[0] = 	(  	(  (if1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z2)[1] = 	(  	(  (if1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z2)[2] = 	(  	(  (if1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  (if1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double  newvx = 	(  	(  x2 - x1 )
 / DT )
 ;

	double  newvy = 	(  	(  y2 - y1 )
 / DT )
 ;

	double  newvz = 	(  	(  z2 - z1 )
 / DT )
 ;

	double  newxx = 	(  x2 - XO )
 ;

	double  newxy = 	(  y2 - YO )
 ;

	double  newxz = 	(  	(  z2 + zmid )
 - ZO )
 ;

(newxx = 	(  newxx + 5.00000000000000000e-01 )
);
(newxy = 	(  newxy + 5.00000000000000000e-01 )
);
(newxz = 	(  newxz + 5.00000000000000000e-01 )
);
((local_particle_head)[0] = newxx);
((local_particle_head)[1] = newxy);
((local_particle_head)[2] = newxz);
((local_particle_head)[3] = newvx);
((local_particle_head)[4] = newvy);
((local_particle_head)[5] = newvz);
}{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

	if (  	(  cid < load0 )
  ){  
		((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
] = (local_particle_head)[stmpg1]);

	}else{
		0;

	 }

}
}}
0;
}	__syncthreads (  )
;

	}else{
		0;

	 }

	if (  	(  load0 != new_load )
  ){  
		((xyzw)[	(  4 * 	(  	(  __idy * numgrid )
 + allgid )
 )
] = new_load);

	}else{
		0;

	 }

}
}}

#ifdef IDX_LOCAL_XLEN
#undef IDX_LOCAL_XLEN 
#endif
#define IDX_LOCAL_XLEN 32
__global__ void  cuda_slab_midp_nr_Bfield_pushJ (double *  inoutput ,int *  xyzw ,double *  cu_cache ,int *  cu_xyzw ,int *  xoffset ,int *  yoffset ,int *  zoffset ,double *  fieldE ,double *  fieldB ,double *  fieldB1 ,double *  fieldE1 ,double *  FoutJ ,long  XLEN ,long  YLEN ,long  ZLEN ,int  ovlp ,long  numvec ,int  num_ele ,long  grid_cache_len ,long  cu_cache_length ,double  DELTA_X ,double  DELTA_Y ,double  DELTA_Z ,double  Mass0 ,double  Charge0 ,double  Deltat ,double  Tori_X0 ,double  r0 ,double  MIN_R0 ,double  Q0 ,double  b0 ,double  zmid ){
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

	long  numgrid = 	(  XLEN * 	(  YLEN * ZLEN )
 )
 ;

	long  numallgrid = 	(  	(  XLEN + 	(  ovlp + ovlp )
 )
 * 	(  	(  YLEN + 	(  ovlp + ovlp )
 )
 * 	(  ZLEN + 	(  ovlp + ovlp )
 )
 )
 )
 ;

	long  blk_len = 	(  numallgrid * num_ele )
 ;

	long  blk_len_x = 	(  XLEN + 	(  ovlp + ovlp )
 )
 ;

	long  blk_len_y = 	(  YLEN + 	(  ovlp + ovlp )
 )
 ;

	long  blk_len_z = 	(  ZLEN + 	(  ovlp + ovlp )
 )
 ;

	long  numgrid_cu = 	(  numgrid * numvec )
 ;

	long  grid_base_offset = 	(  __idy * 	(  numgrid * 	(  grid_cache_len * 6 )
 )
 )
 ;

	int  cu_load = (cu_xyzw)[	(  4 * __idy )
] ;

	int  call_sort = 1 ;

	int  cr_allgid = 0 ;

	int  use_local_particle_position = 1 ;

	int  mdx ;

	int  mdy ;

	int  mdz ;

	__shared__ double   shE0  [375];
	__shared__ double   shB0  [375];
	__shared__ double   shB1  [375];
	__shared__ double   shE1  [375];
	__shared__ double   shJ0  [375];
	__shared__ double   Jtmp_shd  [	(  IDX_LOCAL_XLEN / 32 )
];
{
	long  l1 ;

	for ((l1 = 0) ; 	(  l1 < cu_load )
 ; (l1 = 	(  l1 + 1 )
))
	{
	long  load0 = 1 ;

	long  new_load = load0 ;

	const long  global_idy_tmp = __idy ;

(use_local_particle_position = 1);
	if (  load0  ){  
			double  TX0 = Tori_X0 ;

	long  i_idy = __idy ;

	double  XO = (xoffset)[i_idy] ;

	double  YO = (yoffset)[i_idy] ;

	double  ZO = (zoffset)[i_idy] ;

	double  Midx = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[0] )
):(mdx)) ;

	double  Midy = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[1] )
):(mdy)) ;

	double  Midz = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[2] )
):(mdz)) ;

	if (  	(  Midx < 0 )
  ){  
		(Midx = 0);

	}else{
		0;

	 }

	if (  	(  Midy < 0 )
  ){  
		(Midy = 0);

	}else{
		0;

	 }

	if (  	(  Midz < 0 )
  ){  
		(Midz = 0);

	}else{
		0;

	 }

	if (  	(  Midx > 	(  XLEN - 1 )
 )
  ){  
		(Midx = 	(  XLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midy > 	(  YLEN - 1 )
 )
  ){  
		(Midy = 	(  YLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midz > 	(  ZLEN - 1 )
 )
  ){  
		(Midz = 	(  ZLEN - 1 )
);

	}else{
		0;

	 }

	int  iMidx = Midx ;

	int  iMidy = Midy ;

	int  iMidz = Midz ;

	int  Bidx = 	(  Midx - 1 )
 ;

	int  Bidy = 	(  Midy - 1 )
 ;

	int  Bidz = 	(  Midz - 1 )
 ;

	int  bBidx = 	(  Midx - 2 )
 ;

	int  bBidy = 	(  Midy - 2 )
 ;

	int  bBidz = 	(  Midz - 2 )
 ;

	double  QE_MASS = 	(  Charge0 / Mass0 )
 ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  MYGEN1209 = 0 ;

	for (0 ; 	(  MYGEN1209 < 	(  3 * 5 )
 )
 ; (MYGEN1209 = 	(  MYGEN1209 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1209 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE1 + total_idx )
)[ridx] = (	(  fieldE1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1211 = 0 ;

	for (0 ; 	(  MYGEN1211 < 	(  3 * 5 )
 )
 ; (MYGEN1211 = 	(  MYGEN1211 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1211 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE0 + total_idx )
)[ridx] = (	(  fieldE + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1213 = 0 ;

	for (0 ; 	(  MYGEN1213 < 	(  3 * 5 )
 )
 ; (MYGEN1213 = 	(  MYGEN1213 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1213 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB0 + total_idx )
)[ridx] = (	(  fieldB + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1215 = 0 ;

	for (0 ; 	(  MYGEN1215 < 	(  3 * 5 )
 )
 ; (MYGEN1215 = 	(  MYGEN1215 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1215 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB1 + total_idx )
)[ridx] = (	(  fieldB1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1217 = 0 ;

	for (0 ; 	(  MYGEN1217 < 	(  3 * 5 )
 )
 ; (MYGEN1217 = 	(  MYGEN1217 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1217 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shJ0 + total_idx )
)[ridx] = (	(  FoutJ + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;
{
	int  g_inner ;

	for ((g_inner = 0) ; 	(  g_inner < load0 )
 ; (g_inner = 	(  g_inner + __xlen )
))
	{
	double  simd_mask = 1 ;

	int  g = 	(  g_inner + __idx )
 ;

	int  _gen_long_for_opt_loop_already_idx_0 = 	(  g >= load0 )
 ;

	double   local_particle_head  [6];
{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

((local_particle_head)[stmpg1] = ((	(  cid < load0 )
)?((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
]):((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  g_inner * 6 )
 )
])));
}
}	double  xx1 = (local_particle_head)[0] ;

	double  xy1 = (local_particle_head)[1] ;

	double  xz1 = (local_particle_head)[2] ;

	double  vx0 = (local_particle_head)[3] ;

	double  vy0 = (local_particle_head)[4] ;

	double  vz0 = (local_particle_head)[5] ;

(xx1 = 	(  xx1 + -5.00000000000000000e-01 )
);
(xy1 = 	(  xy1 + -5.00000000000000000e-01 )
);
(xz1 = 	(  xz1 + -5.00000000000000000e-01 )
);
	double  rx = 	(  xx1 - Midx )
 ;

	double  ry = 	(  xy1 - Midy )
 ;

	double  rz = 	(  xz1 - Midz )
 ;

	double  xx0 = 	(  xx1 - 	(  Deltat * vx0 )
 )
 ;

	double  xy0 = 	(  xy1 - 	(  Deltat * vy0 )
 )
 ;

	double  xz0 = 	(  xz1 - 	(  Deltat * vz0 )
 )
 ;

	double  Midx0 = 	floor ( xx0 )
 ;

	double  Midx1 = 	floor ( xx1 )
 ;

	double  Midy0 = 	floor ( xy0 )
 ;

	double  Midy1 = 	floor ( xy1 )
 ;

	double  Midz0 = 	floor ( xz0 )
 ;

	double  Midz1 = 	floor ( xz1 )
 ;

	double  rx0 = 	(  xx0 - Midx0 )
 ;

	double  rx1 = 	(  xx1 - Midx1 )
 ;

	double  ry0 = 	(  xy0 - Midy0 )
 ;

	double  ry1 = 	(  xy1 - Midy1 )
 ;

	double  rz0 = 	(  xz0 - Midz0 )
 ;

	double  rz1 = 	(  xz1 - Midz1 )
 ;

	double  dixx0 = 	(  Midx0 - Midx )
 ;

	double  dixx1 = 	(  Midx1 - Midx )
 ;

	double  dixy0 = 	(  Midy0 - Midy )
 ;

	double  dixy1 = 	(  Midy1 - Midy )
 ;

	double  dixz0 = 	(  Midz0 - Midz )
 ;

	double  dixz1 = 	(  Midz1 - Midz )
 ;

	double   f0_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x0)[i] = 0);
}
}((f0_x0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[0] = 	(  	(  (f0_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 )
);
((f0_x0)[1] = 	(  	(  (f0_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x0)[2] = 	(  	(  (f0_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[3] = 	(  	(  (f0_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[4] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  (f0_x0)[4] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x0)[i] = 0);
}
}((f1_x0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
);
((f1_x0)[0] = 	(  	(  (f1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
);
((f1_x0)[1] = 	(  	(  (f1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  5.00000000000000000e-01 * rx0 )
);
((f1_x0)[2] = 	(  	(  (f1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  (f1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   if1_x0  [5];
((if1_x0)[0] = 1);
((if1_x0)[1] = 1);
((if1_x0)[3] = 0);
((if1_x0)[4] = 0);
((if1_x0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x0)[0] = 	(  	(  (if1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x0)[1] = 	(  	(  (if1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x0)[2] = 	(  	(  (if1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  (if1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f0_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y0)[i] = 0);
}
}((f0_y0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[0] = 	(  	(  (f0_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 )
);
((f0_y0)[1] = 	(  	(  (f0_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y0)[2] = 	(  	(  (f0_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[3] = 	(  	(  (f0_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[4] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  (f0_y0)[4] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y0)[i] = 0);
}
}((f1_y0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
);
((f1_y0)[0] = 	(  	(  (f1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
);
((f1_y0)[1] = 	(  	(  (f1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  5.00000000000000000e-01 * ry0 )
);
((f1_y0)[2] = 	(  	(  (f1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  (f1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   if1_y0  [5];
((if1_y0)[0] = 1);
((if1_y0)[1] = 1);
((if1_y0)[3] = 0);
((if1_y0)[4] = 0);
((if1_y0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y0)[0] = 	(  	(  (if1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y0)[1] = 	(  	(  (if1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y0)[2] = 	(  	(  (if1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  (if1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f0_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z0)[i] = 0);
}
}((f0_z0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[0] = 	(  	(  (f0_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 )
);
((f0_z0)[1] = 	(  	(  (f0_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z0)[2] = 	(  	(  (f0_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[3] = 	(  	(  (f0_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[4] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  (f0_z0)[4] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z0)[i] = 0);
}
}((f1_z0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
);
((f1_z0)[0] = 	(  	(  (f1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
);
((f1_z0)[1] = 	(  	(  (f1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  5.00000000000000000e-01 * rz0 )
);
((f1_z0)[2] = 	(  	(  (f1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  (f1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   if1_z0  [5];
((if1_z0)[0] = 1);
((if1_z0)[1] = 1);
((if1_z0)[3] = 0);
((if1_z0)[4] = 0);
((if1_z0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z0)[0] = 	(  	(  (if1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z0)[1] = 	(  	(  (if1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z0)[2] = 	(  	(  (if1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  (if1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f0_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x1)[i] = 0);
}
}((f0_x1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[0] = 	(  	(  (f0_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 )
);
((f0_x1)[1] = 	(  	(  (f0_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x1)[2] = 	(  	(  (f0_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[3] = 	(  	(  (f0_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[4] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  (f0_x1)[4] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x1)[i] = 0);
}
}((f1_x1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((f1_x1)[0] = 	(  	(  (f1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((f1_x1)[1] = 	(  	(  (f1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  5.00000000000000000e-01 * rx1 )
);
((f1_x1)[2] = 	(  	(  (f1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  (f1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   if1_x1  [5];
((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_x1)[3] = 0);
((if1_x1)[4] = 0);
((if1_x1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x1)[0] = 	(  	(  (if1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x1)[1] = 	(  	(  (if1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x1)[2] = 	(  	(  (if1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  (if1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f0_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y1)[i] = 0);
}
}((f0_y1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[0] = 	(  	(  (f0_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 )
);
((f0_y1)[1] = 	(  	(  (f0_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y1)[2] = 	(  	(  (f0_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[3] = 	(  	(  (f0_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[4] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  (f0_y1)[4] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y1)[i] = 0);
}
}((f1_y1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((f1_y1)[0] = 	(  	(  (f1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((f1_y1)[1] = 	(  	(  (f1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  5.00000000000000000e-01 * ry1 )
);
((f1_y1)[2] = 	(  	(  (f1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  (f1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   if1_y1  [5];
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_y1)[3] = 0);
((if1_y1)[4] = 0);
((if1_y1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y1)[0] = 	(  	(  (if1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y1)[1] = 	(  	(  (if1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y1)[2] = 	(  	(  (if1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  (if1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f0_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z1)[i] = 0);
}
}((f0_z1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[0] = 	(  	(  (f0_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 )
);
((f0_z1)[1] = 	(  	(  (f0_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z1)[2] = 	(  	(  (f0_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[3] = 	(  	(  (f0_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[4] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  (f0_z1)[4] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   f1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z1)[i] = 0);
}
}((f1_z1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((f1_z1)[0] = 	(  	(  (f1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((f1_z1)[1] = 	(  	(  (f1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  5.00000000000000000e-01 * rz1 )
);
((f1_z1)[2] = 	(  	(  (f1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  (f1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   if1_z1  [5];
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((if1_z1)[3] = 0);
((if1_z1)[4] = 0);
((if1_z1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z1)[0] = 	(  	(  (if1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z1)[1] = 	(  	(  (if1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z1)[2] = 	(  	(  (if1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  (if1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double  AllEx = 0 ;

	double  AllEy = 0 ;

	double  AllEz = 0 ;

{
	long  idz ;

	for ((idz = 0) ; 	(  idz < 5 )
 ; (idz = 	(  idz + 1 )
))
	{
{
	long  idy ;

	for ((idy = 0) ; 	(  idy < 5 )
 ; (idy = 	(  idy + 1 )
))
	{
{
	long  idx ;

	for ((idx = 0) ; 	(  idx < 4 )
 ; (idx = 	(  idx + 1 )
))
	{
(AllEx = 	(  AllEx + 	(  	(  (shE0)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_x1)[idx] * 	(  (f0_y1)[idy] * (f0_z1)[idz] )
 )
 )
 )
);
(AllEy = 	(  AllEy + 	(  	(  (shE0)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_y1)[idx] * 	(  (f0_z1)[idy] * (f0_x1)[idz] )
 )
 )
 )
);
(AllEz = 	(  AllEz + 	(  	(  (shE0)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_z1)[idx] * 	(  (f0_x1)[idy] * (f0_y1)[idz] )
 )
 )
 )
);
}
}}
}}
}	double  allincfvx ;

	double  allincfvy ;

	double  allincfvz ;

(allincfvx = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEx )
 )
);
(allincfvy = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEy )
 )
);
(allincfvz = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEz )
 )
);
	double  DT = Deltat ;

{
	double  x0 ;

(x0 = 	(  xx0 + XO )
);
	double  y0 = 	(  xy0 + YO )
 ;

	double  z0 = 	(  	(  xz0 + ZO )
 - zmid )
 ;

	double  x1 = 	(  xx1 + XO )
 ;

	double  y1 = 	(  xy1 + YO )
 ;

	double  z1 = 	(  	(  xz1 + ZO )
 - zmid )
 ;

	double  mzero = 0.00000000000000000e+00 ;

	double  iBx = 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z0)[xyzz] * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 + mzero )
 ;

	double  x2 = 	(  	(  	(  -1.00000000000000000e+00 * x0 )
 + 	(  2.00000000000000000e+00 * x1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvx + 	(  -1.00000000000000000e+00 * iBx )
 )
 )
 )
 )
 )
 ;

	double  rx2 = 	(  	(  x2 - XO )
 - 	floor ( 	(  x2 - XO )
 )
 )
 ;

	double  dixx2 = 	(  	floor ( 	(  x2 - XO )
 )
 - Midx )
 ;

	double   f0_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x2)[i] = 0);
}
}((f0_x2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[0] = 	(  	(  (f0_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 )
);
((f0_x2)[1] = 	(  	(  (f0_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x2)[2] = 	(  	(  (f0_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[3] = 	(  	(  (f0_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[4] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  (f0_x2)[4] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   f1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x2)[i] = 0);
}
}((f1_x2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
((f1_x2)[0] = 	(  	(  (f1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
);
((f1_x2)[1] = 	(  	(  (f1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  5.00000000000000000e-01 * rx2 )
);
((f1_x2)[2] = 	(  	(  (f1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  (f1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   if1_x2  [5];
((if1_x2)[0] = 1);
((if1_x2)[1] = 1);
((if1_x2)[3] = 0);
((if1_x2)[4] = 0);
((if1_x2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x2)[0] = 	(  	(  (if1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x2)[1] = 	(  	(  (if1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x2)[2] = 	(  	(  (if1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  (if1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double  iBy = 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  0.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x1)[xyzx] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z1)[xyzz] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 ;

	double  y2 = 	(  	(  	(  -1.00000000000000000e+00 * y0 )
 + 	(  2.00000000000000000e+00 * y1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvy + 	(  -1.00000000000000000e+00 * iBy )
 )
 )
 )
 )
 )
 ;

	double  ry2 = 	(  	(  y2 - YO )
 - 	floor ( 	(  y2 - YO )
 )
 )
 ;

	double  dixy2 = 	(  	floor ( 	(  y2 - YO )
 )
 - Midy )
 ;

	double   f0_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y2)[i] = 0);
}
}((f0_y2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[0] = 	(  	(  (f0_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 )
);
((f0_y2)[1] = 	(  	(  (f0_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y2)[2] = 	(  	(  (f0_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[3] = 	(  	(  (f0_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[4] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  (f0_y2)[4] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   f1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y2)[i] = 0);
}
}((f1_y2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
((f1_y2)[0] = 	(  	(  (f1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
);
((f1_y2)[1] = 	(  	(  (f1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  5.00000000000000000e-01 * ry2 )
);
((f1_y2)[2] = 	(  	(  (f1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  (f1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   if1_y2  [5];
((if1_y2)[0] = 1);
((if1_y2)[1] = 1);
((if1_y2)[3] = 0);
((if1_y2)[4] = 0);
((if1_y2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y2)[0] = 	(  	(  (if1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y2)[1] = 	(  	(  (if1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y2)[2] = 	(  	(  (if1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  (if1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double  iBz = 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x2)[xyzx] * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 ;

	double  z2 = 	(  	(  	(  -1.00000000000000000e+00 * z0 )
 + 	(  2.00000000000000000e+00 * z1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvz + 	(  -1.00000000000000000e+00 * iBz )
 )
 )
 )
 )
 )
 ;

	double  rz2 = 	(  	(  z2 - 	(  ZO - zmid )
 )
 - 	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 )
 ;

	double  dixz2 = 	(  	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 - Midz )
 ;

	double   f0_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z2)[i] = 0);
}
}((f0_z2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[0] = 	(  	(  (f0_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 )
);
((f0_z2)[1] = 	(  	(  (f0_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z2)[2] = 	(  	(  (f0_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[3] = 	(  	(  (f0_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[4] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  (f0_z2)[4] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   f1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z2)[i] = 0);
}
}((f1_z2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
((f1_z2)[0] = 	(  	(  (f1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
);
((f1_z2)[1] = 	(  	(  (f1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  5.00000000000000000e-01 * rz2 )
);
((f1_z2)[2] = 	(  	(  (f1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  (f1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   if1_z2  [5];
((if1_z2)[0] = 1);
((if1_z2)[1] = 1);
((if1_z2)[3] = 0);
((if1_z2)[4] = 0);
((if1_z2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z2)[0] = 	(  	(  (if1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z2)[1] = 	(  	(  (if1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z2)[2] = 	(  	(  (if1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  (if1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_x1)[xyzx] - (if1_x0)[xyzx] )
 * 	(  (f0_y0)[xyzy] * (f0_z0)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * 	(  (f0_x1)[xyzx] * (f0_z0)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * 	(  (f0_x1)[xyzx] * (f0_y1)[xyzy] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * 	(  (f0_y1)[xyzy] * (f0_z1)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * 	(  (f0_x2)[xyzx] * (f0_z1)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_z2)[xyzz] - (if1_z1)[xyzz] )
 * 	(  (f0_x2)[xyzx] * (f0_y2)[xyzy] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}	double  newvx = 	(  	(  x2 - x1 )
 / DT )
 ;

	double  newvy = 	(  	(  y2 - y1 )
 / DT )
 ;

	double  newvz = 	(  	(  z2 - z1 )
 / DT )
 ;

	double  newxx = 	(  x2 - XO )
 ;

	double  newxy = 	(  y2 - YO )
 ;

	double  newxz = 	(  	(  z2 + zmid )
 - ZO )
 ;

(newxx = 	(  newxx + 5.00000000000000000e-01 )
);
(newxy = 	(  newxy + 5.00000000000000000e-01 )
);
(newxz = 	(  newxz + 5.00000000000000000e-01 )
);
((local_particle_head)[0] = newxx);
((local_particle_head)[1] = newxy);
((local_particle_head)[2] = newxz);
((local_particle_head)[3] = newvx);
((local_particle_head)[4] = newvy);
((local_particle_head)[5] = newvz);
}{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

	if (  	(  cid < load0 )
  ){  
		((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
] = (local_particle_head)[stmpg1]);

	}else{
		0;

	 }

}
}}
0;
}	__syncthreads (  )
;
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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  lgGG817621_1 = 0 ;

	for (0 ; 	(  lgGG817621_1 < 	(  3 * 5 )
 )
 ; (lgGG817621_1 = 	(  lgGG817621_1 + __xlen )
))
	{
	int  ridx = 	(  lgGG817621_1 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  FoutJ + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx] = (	(  shJ0 + total_idx )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;

	}else{
		0;

	 }

}
}{
	long  allgid ;

	for ((allgid = 0) ; 	(  allgid < numgrid )
 ; (allgid = 	(  allgid + 1 )
))
	{
	int  new_load_tmp = (xyzw)[	(  4 * 	(  	(  __idy * numgrid )
 + allgid )
 )
] ;

	long  c_gid = allgid ;

(cr_allgid = allgid);
(use_local_particle_position = 0);
(mdx = 	(  c_gid % XLEN )
);
(mdy = 	(  	(  c_gid / XLEN )
 % YLEN )
);
(mdz = 	(  c_gid / 	(  XLEN * YLEN )
 )
);
	int  load0 = new_load_tmp ;

	int  new_load = new_load_tmp ;

	const long  global_idy_tmp = __idy ;

	if (  load0  ){  
			double  TX0 = Tori_X0 ;

	long  i_idy = __idy ;

	double  XO = (xoffset)[i_idy] ;

	double  YO = (yoffset)[i_idy] ;

	double  ZO = (zoffset)[i_idy] ;

	double  Midx = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[0] )
):(mdx)) ;

	double  Midy = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[1] )
):(mdy)) ;

	double  Midz = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[2] )
):(mdz)) ;

	if (  	(  Midx < 0 )
  ){  
		(Midx = 0);

	}else{
		0;

	 }

	if (  	(  Midy < 0 )
  ){  
		(Midy = 0);

	}else{
		0;

	 }

	if (  	(  Midz < 0 )
  ){  
		(Midz = 0);

	}else{
		0;

	 }

	if (  	(  Midx > 	(  XLEN - 1 )
 )
  ){  
		(Midx = 	(  XLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midy > 	(  YLEN - 1 )
 )
  ){  
		(Midy = 	(  YLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midz > 	(  ZLEN - 1 )
 )
  ){  
		(Midz = 	(  ZLEN - 1 )
);

	}else{
		0;

	 }

	int  iMidx = Midx ;

	int  iMidy = Midy ;

	int  iMidz = Midz ;

	int  Bidx = 	(  Midx - 1 )
 ;

	int  Bidy = 	(  Midy - 1 )
 ;

	int  Bidz = 	(  Midz - 1 )
 ;

	int  bBidx = 	(  Midx - 2 )
 ;

	int  bBidy = 	(  Midy - 2 )
 ;

	int  bBidz = 	(  Midz - 2 )
 ;

	double  QE_MASS = 	(  Charge0 / Mass0 )
 ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  MYGEN1220 = 0 ;

	for (0 ; 	(  MYGEN1220 < 	(  3 * 5 )
 )
 ; (MYGEN1220 = 	(  MYGEN1220 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1220 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE1 + total_idx )
)[ridx] = (	(  fieldE1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1222 = 0 ;

	for (0 ; 	(  MYGEN1222 < 	(  3 * 5 )
 )
 ; (MYGEN1222 = 	(  MYGEN1222 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1222 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE0 + total_idx )
)[ridx] = (	(  fieldE + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1224 = 0 ;

	for (0 ; 	(  MYGEN1224 < 	(  3 * 5 )
 )
 ; (MYGEN1224 = 	(  MYGEN1224 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1224 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB0 + total_idx )
)[ridx] = (	(  fieldB + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1226 = 0 ;

	for (0 ; 	(  MYGEN1226 < 	(  3 * 5 )
 )
 ; (MYGEN1226 = 	(  MYGEN1226 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1226 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB1 + total_idx )
)[ridx] = (	(  fieldB1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1228 = 0 ;

	for (0 ; 	(  MYGEN1228 < 	(  3 * 5 )
 )
 ; (MYGEN1228 = 	(  MYGEN1228 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1228 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shJ0 + total_idx )
)[ridx] = (	(  FoutJ + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;
{
	int  g_inner ;

	for ((g_inner = 0) ; 	(  g_inner < load0 )
 ; (g_inner = 	(  g_inner + __xlen )
))
	{
	double  simd_mask = 1 ;

	int  g = 	(  g_inner + __idx )
 ;

	int  _gen_long_for_opt_loop_already_idx_0 = 	(  g >= load0 )
 ;

	double   local_particle_head  [6];
{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

((local_particle_head)[stmpg1] = ((	(  cid < load0 )
)?((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
]):((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  g_inner * 6 )
 )
])));
}
}	double  xx1 = (local_particle_head)[0] ;

	double  xy1 = (local_particle_head)[1] ;

	double  xz1 = (local_particle_head)[2] ;

	double  vx0 = (local_particle_head)[3] ;

	double  vy0 = (local_particle_head)[4] ;

	double  vz0 = (local_particle_head)[5] ;

(xx1 = 	(  xx1 + -5.00000000000000000e-01 )
);
(xy1 = 	(  xy1 + -5.00000000000000000e-01 )
);
(xz1 = 	(  xz1 + -5.00000000000000000e-01 )
);
	double  rx = 	(  xx1 - Midx )
 ;

	double  ry = 	(  xy1 - Midy )
 ;

	double  rz = 	(  xz1 - Midz )
 ;

	double  xx0 = 	(  xx1 - 	(  Deltat * vx0 )
 )
 ;

	double  xy0 = 	(  xy1 - 	(  Deltat * vy0 )
 )
 ;

	double  xz0 = 	(  xz1 - 	(  Deltat * vz0 )
 )
 ;

	double  Midx0 = 	floor ( xx0 )
 ;

	double  Midx1 = 	floor ( xx1 )
 ;

	double  Midy0 = 	floor ( xy0 )
 ;

	double  Midy1 = 	floor ( xy1 )
 ;

	double  Midz0 = 	floor ( xz0 )
 ;

	double  Midz1 = 	floor ( xz1 )
 ;

	double  rx0 = 	(  xx0 - Midx0 )
 ;

	double  rx1 = 	(  xx1 - Midx1 )
 ;

	double  ry0 = 	(  xy0 - Midy0 )
 ;

	double  ry1 = 	(  xy1 - Midy1 )
 ;

	double  rz0 = 	(  xz0 - Midz0 )
 ;

	double  rz1 = 	(  xz1 - Midz1 )
 ;

	double  dixx0 = 	(  Midx0 - Midx )
 ;

	double  dixx1 = 	(  Midx1 - Midx )
 ;

	double  dixy0 = 	(  Midy0 - Midy )
 ;

	double  dixy1 = 	(  Midy1 - Midy )
 ;

	double  dixz0 = 	(  Midz0 - Midz )
 ;

	double  dixz1 = 	(  Midz1 - Midz )
 ;

	double   f0_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x0)[i] = 0);
}
}((f0_x0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[0] = 	(  	(  (f0_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 )
);
((f0_x0)[1] = 	(  	(  (f0_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x0)[2] = 	(  	(  (f0_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[3] = 	(  	(  (f0_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[4] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  (f0_x0)[4] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x0)[i] = 0);
}
}((f1_x0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
);
((f1_x0)[0] = 	(  	(  (f1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
);
((f1_x0)[1] = 	(  	(  (f1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  5.00000000000000000e-01 * rx0 )
);
((f1_x0)[2] = 	(  	(  (f1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  (f1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   if1_x0  [5];
((if1_x0)[0] = 1);
((if1_x0)[1] = 1);
((if1_x0)[3] = 0);
((if1_x0)[4] = 0);
((if1_x0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x0)[0] = 	(  	(  (if1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x0)[1] = 	(  	(  (if1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x0)[2] = 	(  	(  (if1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  (if1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f0_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y0)[i] = 0);
}
}((f0_y0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[0] = 	(  	(  (f0_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 )
);
((f0_y0)[1] = 	(  	(  (f0_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y0)[2] = 	(  	(  (f0_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[3] = 	(  	(  (f0_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[4] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  (f0_y0)[4] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y0)[i] = 0);
}
}((f1_y0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
);
((f1_y0)[0] = 	(  	(  (f1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
);
((f1_y0)[1] = 	(  	(  (f1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  5.00000000000000000e-01 * ry0 )
);
((f1_y0)[2] = 	(  	(  (f1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  (f1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   if1_y0  [5];
((if1_y0)[0] = 1);
((if1_y0)[1] = 1);
((if1_y0)[3] = 0);
((if1_y0)[4] = 0);
((if1_y0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y0)[0] = 	(  	(  (if1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y0)[1] = 	(  	(  (if1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y0)[2] = 	(  	(  (if1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  (if1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f0_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z0)[i] = 0);
}
}((f0_z0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[0] = 	(  	(  (f0_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 )
);
((f0_z0)[1] = 	(  	(  (f0_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z0)[2] = 	(  	(  (f0_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[3] = 	(  	(  (f0_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[4] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  (f0_z0)[4] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z0)[i] = 0);
}
}((f1_z0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
);
((f1_z0)[0] = 	(  	(  (f1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
);
((f1_z0)[1] = 	(  	(  (f1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  5.00000000000000000e-01 * rz0 )
);
((f1_z0)[2] = 	(  	(  (f1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  (f1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   if1_z0  [5];
((if1_z0)[0] = 1);
((if1_z0)[1] = 1);
((if1_z0)[3] = 0);
((if1_z0)[4] = 0);
((if1_z0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z0)[0] = 	(  	(  (if1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z0)[1] = 	(  	(  (if1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z0)[2] = 	(  	(  (if1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  (if1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f0_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x1)[i] = 0);
}
}((f0_x1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[0] = 	(  	(  (f0_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 )
);
((f0_x1)[1] = 	(  	(  (f0_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x1)[2] = 	(  	(  (f0_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[3] = 	(  	(  (f0_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[4] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  (f0_x1)[4] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x1)[i] = 0);
}
}((f1_x1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((f1_x1)[0] = 	(  	(  (f1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((f1_x1)[1] = 	(  	(  (f1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  5.00000000000000000e-01 * rx1 )
);
((f1_x1)[2] = 	(  	(  (f1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  (f1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   if1_x1  [5];
((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_x1)[3] = 0);
((if1_x1)[4] = 0);
((if1_x1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x1)[0] = 	(  	(  (if1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x1)[1] = 	(  	(  (if1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x1)[2] = 	(  	(  (if1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  (if1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f0_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y1)[i] = 0);
}
}((f0_y1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[0] = 	(  	(  (f0_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 )
);
((f0_y1)[1] = 	(  	(  (f0_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y1)[2] = 	(  	(  (f0_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[3] = 	(  	(  (f0_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[4] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  (f0_y1)[4] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y1)[i] = 0);
}
}((f1_y1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((f1_y1)[0] = 	(  	(  (f1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((f1_y1)[1] = 	(  	(  (f1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  5.00000000000000000e-01 * ry1 )
);
((f1_y1)[2] = 	(  	(  (f1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  (f1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   if1_y1  [5];
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_y1)[3] = 0);
((if1_y1)[4] = 0);
((if1_y1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y1)[0] = 	(  	(  (if1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y1)[1] = 	(  	(  (if1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y1)[2] = 	(  	(  (if1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  (if1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f0_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z1)[i] = 0);
}
}((f0_z1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[0] = 	(  	(  (f0_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 )
);
((f0_z1)[1] = 	(  	(  (f0_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z1)[2] = 	(  	(  (f0_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[3] = 	(  	(  (f0_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[4] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  (f0_z1)[4] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   f1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z1)[i] = 0);
}
}((f1_z1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((f1_z1)[0] = 	(  	(  (f1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((f1_z1)[1] = 	(  	(  (f1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  5.00000000000000000e-01 * rz1 )
);
((f1_z1)[2] = 	(  	(  (f1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  (f1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   if1_z1  [5];
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((if1_z1)[3] = 0);
((if1_z1)[4] = 0);
((if1_z1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z1)[0] = 	(  	(  (if1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z1)[1] = 	(  	(  (if1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z1)[2] = 	(  	(  (if1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  (if1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double  AllEx = 0 ;

	double  AllEy = 0 ;

	double  AllEz = 0 ;

{
	long  idz ;

	for ((idz = 0) ; 	(  idz < 5 )
 ; (idz = 	(  idz + 1 )
))
	{
{
	long  idy ;

	for ((idy = 0) ; 	(  idy < 5 )
 ; (idy = 	(  idy + 1 )
))
	{
{
	long  idx ;

	for ((idx = 0) ; 	(  idx < 4 )
 ; (idx = 	(  idx + 1 )
))
	{
(AllEx = 	(  AllEx + 	(  	(  (shE0)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_x1)[idx] * 	(  (f0_y1)[idy] * (f0_z1)[idz] )
 )
 )
 )
);
(AllEy = 	(  AllEy + 	(  	(  (shE0)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_y1)[idx] * 	(  (f0_z1)[idy] * (f0_x1)[idz] )
 )
 )
 )
);
(AllEz = 	(  AllEz + 	(  	(  (shE0)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_z1)[idx] * 	(  (f0_x1)[idy] * (f0_y1)[idz] )
 )
 )
 )
);
}
}}
}}
}	double  allincfvx ;

	double  allincfvy ;

	double  allincfvz ;

(allincfvx = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEx )
 )
);
(allincfvy = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEy )
 )
);
(allincfvz = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEz )
 )
);
	double  DT = Deltat ;

{
	double  x0 ;

(x0 = 	(  xx0 + XO )
);
	double  y0 = 	(  xy0 + YO )
 ;

	double  z0 = 	(  	(  xz0 + ZO )
 - zmid )
 ;

	double  x1 = 	(  xx1 + XO )
 ;

	double  y1 = 	(  xy1 + YO )
 ;

	double  z1 = 	(  	(  xz1 + ZO )
 - zmid )
 ;

	double  mzero = 0.00000000000000000e+00 ;

	double  iBx = 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z0)[xyzz] * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 + mzero )
 ;

	double  x2 = 	(  	(  	(  -1.00000000000000000e+00 * x0 )
 + 	(  2.00000000000000000e+00 * x1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvx + 	(  -1.00000000000000000e+00 * iBx )
 )
 )
 )
 )
 )
 ;

	double  rx2 = 	(  	(  x2 - XO )
 - 	floor ( 	(  x2 - XO )
 )
 )
 ;

	double  dixx2 = 	(  	floor ( 	(  x2 - XO )
 )
 - Midx )
 ;

	double   f0_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x2)[i] = 0);
}
}((f0_x2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[0] = 	(  	(  (f0_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 )
);
((f0_x2)[1] = 	(  	(  (f0_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x2)[2] = 	(  	(  (f0_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[3] = 	(  	(  (f0_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[4] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  (f0_x2)[4] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   f1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x2)[i] = 0);
}
}((f1_x2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
((f1_x2)[0] = 	(  	(  (f1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
);
((f1_x2)[1] = 	(  	(  (f1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  5.00000000000000000e-01 * rx2 )
);
((f1_x2)[2] = 	(  	(  (f1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  (f1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   if1_x2  [5];
((if1_x2)[0] = 1);
((if1_x2)[1] = 1);
((if1_x2)[3] = 0);
((if1_x2)[4] = 0);
((if1_x2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x2)[0] = 	(  	(  (if1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x2)[1] = 	(  	(  (if1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x2)[2] = 	(  	(  (if1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  (if1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double  iBy = 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  0.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x1)[xyzx] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z1)[xyzz] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 ;

	double  y2 = 	(  	(  	(  -1.00000000000000000e+00 * y0 )
 + 	(  2.00000000000000000e+00 * y1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvy + 	(  -1.00000000000000000e+00 * iBy )
 )
 )
 )
 )
 )
 ;

	double  ry2 = 	(  	(  y2 - YO )
 - 	floor ( 	(  y2 - YO )
 )
 )
 ;

	double  dixy2 = 	(  	floor ( 	(  y2 - YO )
 )
 - Midy )
 ;

	double   f0_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y2)[i] = 0);
}
}((f0_y2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[0] = 	(  	(  (f0_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 )
);
((f0_y2)[1] = 	(  	(  (f0_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y2)[2] = 	(  	(  (f0_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[3] = 	(  	(  (f0_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[4] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  (f0_y2)[4] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   f1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y2)[i] = 0);
}
}((f1_y2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
((f1_y2)[0] = 	(  	(  (f1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
);
((f1_y2)[1] = 	(  	(  (f1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  5.00000000000000000e-01 * ry2 )
);
((f1_y2)[2] = 	(  	(  (f1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  (f1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   if1_y2  [5];
((if1_y2)[0] = 1);
((if1_y2)[1] = 1);
((if1_y2)[3] = 0);
((if1_y2)[4] = 0);
((if1_y2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y2)[0] = 	(  	(  (if1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y2)[1] = 	(  	(  (if1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y2)[2] = 	(  	(  (if1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  (if1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double  iBz = 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x2)[xyzx] * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 ;

	double  z2 = 	(  	(  	(  -1.00000000000000000e+00 * z0 )
 + 	(  2.00000000000000000e+00 * z1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvz + 	(  -1.00000000000000000e+00 * iBz )
 )
 )
 )
 )
 )
 ;

	double  rz2 = 	(  	(  z2 - 	(  ZO - zmid )
 )
 - 	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 )
 ;

	double  dixz2 = 	(  	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 - Midz )
 ;

	double   f0_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z2)[i] = 0);
}
}((f0_z2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[0] = 	(  	(  (f0_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 )
);
((f0_z2)[1] = 	(  	(  (f0_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z2)[2] = 	(  	(  (f0_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[3] = 	(  	(  (f0_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[4] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  (f0_z2)[4] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   f1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z2)[i] = 0);
}
}((f1_z2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
((f1_z2)[0] = 	(  	(  (f1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
);
((f1_z2)[1] = 	(  	(  (f1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  5.00000000000000000e-01 * rz2 )
);
((f1_z2)[2] = 	(  	(  (f1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  (f1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   if1_z2  [5];
((if1_z2)[0] = 1);
((if1_z2)[1] = 1);
((if1_z2)[3] = 0);
((if1_z2)[4] = 0);
((if1_z2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z2)[0] = 	(  	(  (if1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z2)[1] = 	(  	(  (if1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z2)[2] = 	(  	(  (if1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  (if1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_x1)[xyzx] - (if1_x0)[xyzx] )
 * 	(  (f0_y0)[xyzy] * (f0_z0)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * 	(  (f0_x1)[xyzx] * (f0_z0)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * 	(  (f0_x1)[xyzx] * (f0_y1)[xyzy] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * 	(  (f0_y1)[xyzy] * (f0_z1)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * 	(  (f0_x2)[xyzx] * (f0_z1)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_z2)[xyzz] - (if1_z1)[xyzz] )
 * 	(  (f0_x2)[xyzx] * (f0_y2)[xyzy] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}	double  newvx = 	(  	(  x2 - x1 )
 / DT )
 ;

	double  newvy = 	(  	(  y2 - y1 )
 / DT )
 ;

	double  newvz = 	(  	(  z2 - z1 )
 / DT )
 ;

	double  newxx = 	(  x2 - XO )
 ;

	double  newxy = 	(  y2 - YO )
 ;

	double  newxz = 	(  	(  z2 + zmid )
 - ZO )
 ;

(newxx = 	(  newxx + 5.00000000000000000e-01 )
);
(newxy = 	(  newxy + 5.00000000000000000e-01 )
);
(newxz = 	(  newxz + 5.00000000000000000e-01 )
);
((local_particle_head)[0] = newxx);
((local_particle_head)[1] = newxy);
((local_particle_head)[2] = newxz);
((local_particle_head)[3] = newvx);
((local_particle_head)[4] = newvy);
((local_particle_head)[5] = newvz);
}{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

	if (  	(  cid < load0 )
  ){  
		((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
] = (local_particle_head)[stmpg1]);

	}else{
		0;

	 }

}
}}
0;
}	__syncthreads (  )
;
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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  lgGG817621_1 = 0 ;

	for (0 ; 	(  lgGG817621_1 < 	(  3 * 5 )
 )
 ; (lgGG817621_1 = 	(  lgGG817621_1 + __xlen )
))
	{
	int  ridx = 	(  lgGG817621_1 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  FoutJ + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx] = (	(  shJ0 + total_idx )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;

	}else{
		0;

	 }

	if (  	(  load0 != new_load )
  ){  
		((xyzw)[	(  4 * 	(  	(  __idy * numgrid )
 + allgid )
 )
] = new_load);

	}else{
		0;

	 }

}
}}

#ifdef IDX_LOCAL_XLEN
#undef IDX_LOCAL_XLEN 
#endif
#define IDX_LOCAL_XLEN 32
__global__ void  cuda_slab_midp_nr_Bfield_pushJ_nopush_par (double *  inoutput ,int *  xyzw ,double *  cu_cache ,int *  cu_xyzw ,int *  xoffset ,int *  yoffset ,int *  zoffset ,double *  fieldE ,double *  fieldB ,double *  fieldB1 ,double *  fieldE1 ,double *  FoutJ ,long  XLEN ,long  YLEN ,long  ZLEN ,int  ovlp ,long  numvec ,int  num_ele ,long  grid_cache_len ,long  cu_cache_length ,double  DELTA_X ,double  DELTA_Y ,double  DELTA_Z ,double  Mass0 ,double  Charge0 ,double  Deltat ,double  Tori_X0 ,double  r0 ,double  MIN_R0 ,double  Q0 ,double  b0 ,double  zmid ){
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

	long  numgrid = 	(  XLEN * 	(  YLEN * ZLEN )
 )
 ;

	long  numallgrid = 	(  	(  XLEN + 	(  ovlp + ovlp )
 )
 * 	(  	(  YLEN + 	(  ovlp + ovlp )
 )
 * 	(  ZLEN + 	(  ovlp + ovlp )
 )
 )
 )
 ;

	long  blk_len = 	(  numallgrid * num_ele )
 ;

	long  blk_len_x = 	(  XLEN + 	(  ovlp + ovlp )
 )
 ;

	long  blk_len_y = 	(  YLEN + 	(  ovlp + ovlp )
 )
 ;

	long  blk_len_z = 	(  ZLEN + 	(  ovlp + ovlp )
 )
 ;

	long  numgrid_cu = 	(  numgrid * numvec )
 ;

	long  grid_base_offset = 	(  __idy * 	(  numgrid * 	(  grid_cache_len * 6 )
 )
 )
 ;

	int  cu_load = (cu_xyzw)[	(  4 * __idy )
] ;

	int  call_sort = 1 ;

	int  cr_allgid = 0 ;

	int  use_local_particle_position = 1 ;

	int  mdx ;

	int  mdy ;

	int  mdz ;

	__shared__ double   shE0  [375];
	__shared__ double   shB0  [375];
	__shared__ double   shB1  [375];
	__shared__ double   shE1  [375];
	__shared__ double   shJ0  [375];
	__shared__ double   Jtmp_shd  [	(  IDX_LOCAL_XLEN / 32 )
];
{
	long  l1 ;

	for ((l1 = 0) ; 	(  l1 < cu_load )
 ; (l1 = 	(  l1 + 1 )
))
	{
	long  load0 = 1 ;

	long  new_load = load0 ;

	const long  global_idy_tmp = __idy ;

(use_local_particle_position = 1);
	if (  load0  ){  
			double  TX0 = Tori_X0 ;

	long  i_idy = __idy ;

	double  XO = (xoffset)[i_idy] ;

	double  YO = (yoffset)[i_idy] ;

	double  ZO = (zoffset)[i_idy] ;

	double  Midx = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[0] )
):(mdx)) ;

	double  Midy = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[1] )
):(mdy)) ;

	double  Midz = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[2] )
):(mdz)) ;

	if (  	(  Midx < 0 )
  ){  
		(Midx = 0);

	}else{
		0;

	 }

	if (  	(  Midy < 0 )
  ){  
		(Midy = 0);

	}else{
		0;

	 }

	if (  	(  Midz < 0 )
  ){  
		(Midz = 0);

	}else{
		0;

	 }

	if (  	(  Midx > 	(  XLEN - 1 )
 )
  ){  
		(Midx = 	(  XLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midy > 	(  YLEN - 1 )
 )
  ){  
		(Midy = 	(  YLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midz > 	(  ZLEN - 1 )
 )
  ){  
		(Midz = 	(  ZLEN - 1 )
);

	}else{
		0;

	 }

	int  iMidx = Midx ;

	int  iMidy = Midy ;

	int  iMidz = Midz ;

	int  Bidx = 	(  Midx - 1 )
 ;

	int  Bidy = 	(  Midy - 1 )
 ;

	int  Bidz = 	(  Midz - 1 )
 ;

	int  bBidx = 	(  Midx - 2 )
 ;

	int  bBidy = 	(  Midy - 2 )
 ;

	int  bBidz = 	(  Midz - 2 )
 ;

	double  QE_MASS = 	(  Charge0 / Mass0 )
 ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  MYGEN1231 = 0 ;

	for (0 ; 	(  MYGEN1231 < 	(  3 * 5 )
 )
 ; (MYGEN1231 = 	(  MYGEN1231 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1231 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE1 + total_idx )
)[ridx] = (	(  fieldE1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1233 = 0 ;

	for (0 ; 	(  MYGEN1233 < 	(  3 * 5 )
 )
 ; (MYGEN1233 = 	(  MYGEN1233 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1233 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE0 + total_idx )
)[ridx] = (	(  fieldE + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1235 = 0 ;

	for (0 ; 	(  MYGEN1235 < 	(  3 * 5 )
 )
 ; (MYGEN1235 = 	(  MYGEN1235 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1235 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB0 + total_idx )
)[ridx] = (	(  fieldB + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1237 = 0 ;

	for (0 ; 	(  MYGEN1237 < 	(  3 * 5 )
 )
 ; (MYGEN1237 = 	(  MYGEN1237 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1237 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB1 + total_idx )
)[ridx] = (	(  fieldB1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1239 = 0 ;

	for (0 ; 	(  MYGEN1239 < 	(  3 * 5 )
 )
 ; (MYGEN1239 = 	(  MYGEN1239 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1239 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shJ0 + total_idx )
)[ridx] = (	(  FoutJ + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;
{
	int  g_inner ;

	for ((g_inner = 0) ; 	(  g_inner < load0 )
 ; (g_inner = 	(  g_inner + __xlen )
))
	{
	double  simd_mask = 1 ;

	int  g = 	(  g_inner + __idx )
 ;

	int  _gen_long_for_opt_loop_already_idx_0 = 	(  g >= load0 )
 ;

	double   local_particle_head  [6];
{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

((local_particle_head)[stmpg1] = ((	(  cid < load0 )
)?((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
]):((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  g_inner * 6 )
 )
])));
}
}	double  xx1 = (local_particle_head)[0] ;

	double  xy1 = (local_particle_head)[1] ;

	double  xz1 = (local_particle_head)[2] ;

	double  vx0 = (local_particle_head)[3] ;

	double  vy0 = (local_particle_head)[4] ;

	double  vz0 = (local_particle_head)[5] ;

(xx1 = 	(  xx1 + -5.00000000000000000e-01 )
);
(xy1 = 	(  xy1 + -5.00000000000000000e-01 )
);
(xz1 = 	(  xz1 + -5.00000000000000000e-01 )
);
	double  rx = 	(  xx1 - Midx )
 ;

	double  ry = 	(  xy1 - Midy )
 ;

	double  rz = 	(  xz1 - Midz )
 ;

	double  xx0 = 	(  xx1 - 	(  Deltat * vx0 )
 )
 ;

	double  xy0 = 	(  xy1 - 	(  Deltat * vy0 )
 )
 ;

	double  xz0 = 	(  xz1 - 	(  Deltat * vz0 )
 )
 ;

	double  Midx0 = 	floor ( xx0 )
 ;

	double  Midx1 = 	floor ( xx1 )
 ;

	double  Midy0 = 	floor ( xy0 )
 ;

	double  Midy1 = 	floor ( xy1 )
 ;

	double  Midz0 = 	floor ( xz0 )
 ;

	double  Midz1 = 	floor ( xz1 )
 ;

	double  rx0 = 	(  xx0 - Midx0 )
 ;

	double  rx1 = 	(  xx1 - Midx1 )
 ;

	double  ry0 = 	(  xy0 - Midy0 )
 ;

	double  ry1 = 	(  xy1 - Midy1 )
 ;

	double  rz0 = 	(  xz0 - Midz0 )
 ;

	double  rz1 = 	(  xz1 - Midz1 )
 ;

	double  dixx0 = 	(  Midx0 - Midx )
 ;

	double  dixx1 = 	(  Midx1 - Midx )
 ;

	double  dixy0 = 	(  Midy0 - Midy )
 ;

	double  dixy1 = 	(  Midy1 - Midy )
 ;

	double  dixz0 = 	(  Midz0 - Midz )
 ;

	double  dixz1 = 	(  Midz1 - Midz )
 ;

	double   f0_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x0)[i] = 0);
}
}((f0_x0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[0] = 	(  	(  (f0_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 )
);
((f0_x0)[1] = 	(  	(  (f0_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x0)[2] = 	(  	(  (f0_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[3] = 	(  	(  (f0_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[4] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  (f0_x0)[4] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x0)[i] = 0);
}
}((f1_x0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
);
((f1_x0)[0] = 	(  	(  (f1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
);
((f1_x0)[1] = 	(  	(  (f1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  5.00000000000000000e-01 * rx0 )
);
((f1_x0)[2] = 	(  	(  (f1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  (f1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   if1_x0  [5];
((if1_x0)[0] = 1);
((if1_x0)[1] = 1);
((if1_x0)[3] = 0);
((if1_x0)[4] = 0);
((if1_x0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x0)[0] = 	(  	(  (if1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x0)[1] = 	(  	(  (if1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x0)[2] = 	(  	(  (if1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  (if1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f0_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y0)[i] = 0);
}
}((f0_y0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[0] = 	(  	(  (f0_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 )
);
((f0_y0)[1] = 	(  	(  (f0_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y0)[2] = 	(  	(  (f0_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[3] = 	(  	(  (f0_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[4] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  (f0_y0)[4] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y0)[i] = 0);
}
}((f1_y0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
);
((f1_y0)[0] = 	(  	(  (f1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
);
((f1_y0)[1] = 	(  	(  (f1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  5.00000000000000000e-01 * ry0 )
);
((f1_y0)[2] = 	(  	(  (f1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  (f1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   if1_y0  [5];
((if1_y0)[0] = 1);
((if1_y0)[1] = 1);
((if1_y0)[3] = 0);
((if1_y0)[4] = 0);
((if1_y0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y0)[0] = 	(  	(  (if1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y0)[1] = 	(  	(  (if1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y0)[2] = 	(  	(  (if1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  (if1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f0_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z0)[i] = 0);
}
}((f0_z0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[0] = 	(  	(  (f0_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 )
);
((f0_z0)[1] = 	(  	(  (f0_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z0)[2] = 	(  	(  (f0_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[3] = 	(  	(  (f0_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[4] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  (f0_z0)[4] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z0)[i] = 0);
}
}((f1_z0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
);
((f1_z0)[0] = 	(  	(  (f1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
);
((f1_z0)[1] = 	(  	(  (f1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  5.00000000000000000e-01 * rz0 )
);
((f1_z0)[2] = 	(  	(  (f1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  (f1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   if1_z0  [5];
((if1_z0)[0] = 1);
((if1_z0)[1] = 1);
((if1_z0)[3] = 0);
((if1_z0)[4] = 0);
((if1_z0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z0)[0] = 	(  	(  (if1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z0)[1] = 	(  	(  (if1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z0)[2] = 	(  	(  (if1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  (if1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f0_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x1)[i] = 0);
}
}((f0_x1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[0] = 	(  	(  (f0_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 )
);
((f0_x1)[1] = 	(  	(  (f0_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x1)[2] = 	(  	(  (f0_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[3] = 	(  	(  (f0_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[4] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  (f0_x1)[4] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x1)[i] = 0);
}
}((f1_x1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((f1_x1)[0] = 	(  	(  (f1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((f1_x1)[1] = 	(  	(  (f1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  5.00000000000000000e-01 * rx1 )
);
((f1_x1)[2] = 	(  	(  (f1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  (f1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   if1_x1  [5];
((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_x1)[3] = 0);
((if1_x1)[4] = 0);
((if1_x1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x1)[0] = 	(  	(  (if1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x1)[1] = 	(  	(  (if1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x1)[2] = 	(  	(  (if1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  (if1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f0_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y1)[i] = 0);
}
}((f0_y1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[0] = 	(  	(  (f0_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 )
);
((f0_y1)[1] = 	(  	(  (f0_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y1)[2] = 	(  	(  (f0_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[3] = 	(  	(  (f0_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[4] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  (f0_y1)[4] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y1)[i] = 0);
}
}((f1_y1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((f1_y1)[0] = 	(  	(  (f1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((f1_y1)[1] = 	(  	(  (f1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  5.00000000000000000e-01 * ry1 )
);
((f1_y1)[2] = 	(  	(  (f1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  (f1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   if1_y1  [5];
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_y1)[3] = 0);
((if1_y1)[4] = 0);
((if1_y1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y1)[0] = 	(  	(  (if1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y1)[1] = 	(  	(  (if1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y1)[2] = 	(  	(  (if1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  (if1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f0_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z1)[i] = 0);
}
}((f0_z1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[0] = 	(  	(  (f0_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 )
);
((f0_z1)[1] = 	(  	(  (f0_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z1)[2] = 	(  	(  (f0_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[3] = 	(  	(  (f0_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[4] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  (f0_z1)[4] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   f1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z1)[i] = 0);
}
}((f1_z1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((f1_z1)[0] = 	(  	(  (f1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((f1_z1)[1] = 	(  	(  (f1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  5.00000000000000000e-01 * rz1 )
);
((f1_z1)[2] = 	(  	(  (f1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  (f1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   if1_z1  [5];
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((if1_z1)[3] = 0);
((if1_z1)[4] = 0);
((if1_z1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z1)[0] = 	(  	(  (if1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z1)[1] = 	(  	(  (if1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z1)[2] = 	(  	(  (if1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  (if1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double  AllEx = 0 ;

	double  AllEy = 0 ;

	double  AllEz = 0 ;

{
	long  idz ;

	for ((idz = 0) ; 	(  idz < 5 )
 ; (idz = 	(  idz + 1 )
))
	{
{
	long  idy ;

	for ((idy = 0) ; 	(  idy < 5 )
 ; (idy = 	(  idy + 1 )
))
	{
{
	long  idx ;

	for ((idx = 0) ; 	(  idx < 4 )
 ; (idx = 	(  idx + 1 )
))
	{
(AllEx = 	(  AllEx + 	(  	(  (shE0)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_x1)[idx] * 	(  (f0_y1)[idy] * (f0_z1)[idz] )
 )
 )
 )
);
(AllEy = 	(  AllEy + 	(  	(  (shE0)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_y1)[idx] * 	(  (f0_z1)[idy] * (f0_x1)[idz] )
 )
 )
 )
);
(AllEz = 	(  AllEz + 	(  	(  (shE0)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_z1)[idx] * 	(  (f0_x1)[idy] * (f0_y1)[idz] )
 )
 )
 )
);
}
}}
}}
}	double  allincfvx ;

	double  allincfvy ;

	double  allincfvz ;

(allincfvx = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEx )
 )
);
(allincfvy = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEy )
 )
);
(allincfvz = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEz )
 )
);
	double  DT = Deltat ;

{
	double  x0 ;

(x0 = 	(  xx0 + XO )
);
	double  y0 = 	(  xy0 + YO )
 ;

	double  z0 = 	(  	(  xz0 + ZO )
 - zmid )
 ;

	double  x1 = 	(  xx1 + XO )
 ;

	double  y1 = 	(  xy1 + YO )
 ;

	double  z1 = 	(  	(  xz1 + ZO )
 - zmid )
 ;

	double  mzero = 0.00000000000000000e+00 ;

	double  iBx = 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z0)[xyzz] * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 + mzero )
 ;

	double  x2 = 	(  	(  	(  -1.00000000000000000e+00 * x0 )
 + 	(  2.00000000000000000e+00 * x1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvx + 	(  -1.00000000000000000e+00 * iBx )
 )
 )
 )
 )
 )
 ;

	double  rx2 = 	(  	(  x2 - XO )
 - 	floor ( 	(  x2 - XO )
 )
 )
 ;

	double  dixx2 = 	(  	floor ( 	(  x2 - XO )
 )
 - Midx )
 ;

	double   f0_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x2)[i] = 0);
}
}((f0_x2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[0] = 	(  	(  (f0_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 )
);
((f0_x2)[1] = 	(  	(  (f0_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x2)[2] = 	(  	(  (f0_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[3] = 	(  	(  (f0_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[4] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  (f0_x2)[4] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   f1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x2)[i] = 0);
}
}((f1_x2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
((f1_x2)[0] = 	(  	(  (f1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
);
((f1_x2)[1] = 	(  	(  (f1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  5.00000000000000000e-01 * rx2 )
);
((f1_x2)[2] = 	(  	(  (f1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  (f1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   if1_x2  [5];
((if1_x2)[0] = 1);
((if1_x2)[1] = 1);
((if1_x2)[3] = 0);
((if1_x2)[4] = 0);
((if1_x2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x2)[0] = 	(  	(  (if1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x2)[1] = 	(  	(  (if1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x2)[2] = 	(  	(  (if1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  (if1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double  iBy = 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  0.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x1)[xyzx] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z1)[xyzz] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 ;

	double  y2 = 	(  	(  	(  -1.00000000000000000e+00 * y0 )
 + 	(  2.00000000000000000e+00 * y1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvy + 	(  -1.00000000000000000e+00 * iBy )
 )
 )
 )
 )
 )
 ;

	double  ry2 = 	(  	(  y2 - YO )
 - 	floor ( 	(  y2 - YO )
 )
 )
 ;

	double  dixy2 = 	(  	floor ( 	(  y2 - YO )
 )
 - Midy )
 ;

	double   f0_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y2)[i] = 0);
}
}((f0_y2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[0] = 	(  	(  (f0_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 )
);
((f0_y2)[1] = 	(  	(  (f0_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y2)[2] = 	(  	(  (f0_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[3] = 	(  	(  (f0_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[4] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  (f0_y2)[4] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   f1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y2)[i] = 0);
}
}((f1_y2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
((f1_y2)[0] = 	(  	(  (f1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
);
((f1_y2)[1] = 	(  	(  (f1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  5.00000000000000000e-01 * ry2 )
);
((f1_y2)[2] = 	(  	(  (f1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  (f1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   if1_y2  [5];
((if1_y2)[0] = 1);
((if1_y2)[1] = 1);
((if1_y2)[3] = 0);
((if1_y2)[4] = 0);
((if1_y2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y2)[0] = 	(  	(  (if1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y2)[1] = 	(  	(  (if1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y2)[2] = 	(  	(  (if1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  (if1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double  iBz = 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x2)[xyzx] * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 ;

	double  z2 = 	(  	(  	(  -1.00000000000000000e+00 * z0 )
 + 	(  2.00000000000000000e+00 * z1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvz + 	(  -1.00000000000000000e+00 * iBz )
 )
 )
 )
 )
 )
 ;

	double  rz2 = 	(  	(  z2 - 	(  ZO - zmid )
 )
 - 	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 )
 ;

	double  dixz2 = 	(  	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 - Midz )
 ;

	double   f0_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z2)[i] = 0);
}
}((f0_z2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[0] = 	(  	(  (f0_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 )
);
((f0_z2)[1] = 	(  	(  (f0_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z2)[2] = 	(  	(  (f0_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[3] = 	(  	(  (f0_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[4] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  (f0_z2)[4] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   f1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z2)[i] = 0);
}
}((f1_z2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
((f1_z2)[0] = 	(  	(  (f1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
);
((f1_z2)[1] = 	(  	(  (f1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  5.00000000000000000e-01 * rz2 )
);
((f1_z2)[2] = 	(  	(  (f1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  (f1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   if1_z2  [5];
((if1_z2)[0] = 1);
((if1_z2)[1] = 1);
((if1_z2)[3] = 0);
((if1_z2)[4] = 0);
((if1_z2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z2)[0] = 	(  	(  (if1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z2)[1] = 	(  	(  (if1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z2)[2] = 	(  	(  (if1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  (if1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_x1)[xyzx] - (if1_x0)[xyzx] )
 * 	(  (f0_y0)[xyzy] * (f0_z0)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * 	(  (f0_x1)[xyzx] * (f0_z0)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * 	(  (f0_x1)[xyzx] * (f0_y1)[xyzy] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * 	(  (f0_y1)[xyzy] * (f0_z1)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * 	(  (f0_x2)[xyzx] * (f0_z1)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_z2)[xyzz] - (if1_z1)[xyzz] )
 * 	(  (f0_x2)[xyzx] * (f0_y2)[xyzy] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}	double  newvx = 	(  	(  x2 - x1 )
 / DT )
 ;

	double  newvy = 	(  	(  y2 - y1 )
 / DT )
 ;

	double  newvz = 	(  	(  z2 - z1 )
 / DT )
 ;

	double  newxx = 	(  x2 - XO )
 ;

	double  newxy = 	(  y2 - YO )
 ;

	double  newxz = 	(  	(  z2 + zmid )
 - ZO )
 ;

(newxx = 	(  newxx + 5.00000000000000000e-01 )
);
(newxy = 	(  newxy + 5.00000000000000000e-01 )
);
(newxz = 	(  newxz + 5.00000000000000000e-01 )
);
}{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

	if (  	(  cid < load0 )
  ){  
		((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
] = (local_particle_head)[stmpg1]);

	}else{
		0;

	 }

}
}}
0;
}	__syncthreads (  )
;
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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  lgGG817621_1 = 0 ;

	for (0 ; 	(  lgGG817621_1 < 	(  3 * 5 )
 )
 ; (lgGG817621_1 = 	(  lgGG817621_1 + __xlen )
))
	{
	int  ridx = 	(  lgGG817621_1 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  FoutJ + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx] = (	(  shJ0 + total_idx )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;

	}else{
		0;

	 }

}
}{
	long  allgid ;

	for ((allgid = 0) ; 	(  allgid < numgrid )
 ; (allgid = 	(  allgid + 1 )
))
	{
	int  new_load_tmp = (xyzw)[	(  4 * 	(  	(  __idy * numgrid )
 + allgid )
 )
] ;

	long  c_gid = allgid ;

(cr_allgid = allgid);
(use_local_particle_position = 0);
(mdx = 	(  c_gid % XLEN )
);
(mdy = 	(  	(  c_gid / XLEN )
 % YLEN )
);
(mdz = 	(  c_gid / 	(  XLEN * YLEN )
 )
);
	int  load0 = new_load_tmp ;

	int  new_load = new_load_tmp ;

	const long  global_idy_tmp = __idy ;

	if (  load0  ){  
			double  TX0 = Tori_X0 ;

	long  i_idy = __idy ;

	double  XO = (xoffset)[i_idy] ;

	double  YO = (yoffset)[i_idy] ;

	double  ZO = (zoffset)[i_idy] ;

	double  Midx = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[0] )
):(mdx)) ;

	double  Midy = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[1] )
):(mdy)) ;

	double  Midz = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[2] )
):(mdz)) ;

	if (  	(  Midx < 0 )
  ){  
		(Midx = 0);

	}else{
		0;

	 }

	if (  	(  Midy < 0 )
  ){  
		(Midy = 0);

	}else{
		0;

	 }

	if (  	(  Midz < 0 )
  ){  
		(Midz = 0);

	}else{
		0;

	 }

	if (  	(  Midx > 	(  XLEN - 1 )
 )
  ){  
		(Midx = 	(  XLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midy > 	(  YLEN - 1 )
 )
  ){  
		(Midy = 	(  YLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midz > 	(  ZLEN - 1 )
 )
  ){  
		(Midz = 	(  ZLEN - 1 )
);

	}else{
		0;

	 }

	int  iMidx = Midx ;

	int  iMidy = Midy ;

	int  iMidz = Midz ;

	int  Bidx = 	(  Midx - 1 )
 ;

	int  Bidy = 	(  Midy - 1 )
 ;

	int  Bidz = 	(  Midz - 1 )
 ;

	int  bBidx = 	(  Midx - 2 )
 ;

	int  bBidy = 	(  Midy - 2 )
 ;

	int  bBidz = 	(  Midz - 2 )
 ;

	double  QE_MASS = 	(  Charge0 / Mass0 )
 ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  MYGEN1242 = 0 ;

	for (0 ; 	(  MYGEN1242 < 	(  3 * 5 )
 )
 ; (MYGEN1242 = 	(  MYGEN1242 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1242 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE1 + total_idx )
)[ridx] = (	(  fieldE1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1244 = 0 ;

	for (0 ; 	(  MYGEN1244 < 	(  3 * 5 )
 )
 ; (MYGEN1244 = 	(  MYGEN1244 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1244 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE0 + total_idx )
)[ridx] = (	(  fieldE + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1246 = 0 ;

	for (0 ; 	(  MYGEN1246 < 	(  3 * 5 )
 )
 ; (MYGEN1246 = 	(  MYGEN1246 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1246 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB0 + total_idx )
)[ridx] = (	(  fieldB + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1248 = 0 ;

	for (0 ; 	(  MYGEN1248 < 	(  3 * 5 )
 )
 ; (MYGEN1248 = 	(  MYGEN1248 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1248 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB1 + total_idx )
)[ridx] = (	(  fieldB1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1250 = 0 ;

	for (0 ; 	(  MYGEN1250 < 	(  3 * 5 )
 )
 ; (MYGEN1250 = 	(  MYGEN1250 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1250 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shJ0 + total_idx )
)[ridx] = (	(  FoutJ + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;
{
	int  g_inner ;

	for ((g_inner = 0) ; 	(  g_inner < load0 )
 ; (g_inner = 	(  g_inner + __xlen )
))
	{
	double  simd_mask = 1 ;

	int  g = 	(  g_inner + __idx )
 ;

	int  _gen_long_for_opt_loop_already_idx_0 = 	(  g >= load0 )
 ;

	double   local_particle_head  [6];
{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

((local_particle_head)[stmpg1] = ((	(  cid < load0 )
)?((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
]):((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  g_inner * 6 )
 )
])));
}
}	double  xx1 = (local_particle_head)[0] ;

	double  xy1 = (local_particle_head)[1] ;

	double  xz1 = (local_particle_head)[2] ;

	double  vx0 = (local_particle_head)[3] ;

	double  vy0 = (local_particle_head)[4] ;

	double  vz0 = (local_particle_head)[5] ;

(xx1 = 	(  xx1 + -5.00000000000000000e-01 )
);
(xy1 = 	(  xy1 + -5.00000000000000000e-01 )
);
(xz1 = 	(  xz1 + -5.00000000000000000e-01 )
);
	double  rx = 	(  xx1 - Midx )
 ;

	double  ry = 	(  xy1 - Midy )
 ;

	double  rz = 	(  xz1 - Midz )
 ;

	double  xx0 = 	(  xx1 - 	(  Deltat * vx0 )
 )
 ;

	double  xy0 = 	(  xy1 - 	(  Deltat * vy0 )
 )
 ;

	double  xz0 = 	(  xz1 - 	(  Deltat * vz0 )
 )
 ;

	double  Midx0 = 	floor ( xx0 )
 ;

	double  Midx1 = 	floor ( xx1 )
 ;

	double  Midy0 = 	floor ( xy0 )
 ;

	double  Midy1 = 	floor ( xy1 )
 ;

	double  Midz0 = 	floor ( xz0 )
 ;

	double  Midz1 = 	floor ( xz1 )
 ;

	double  rx0 = 	(  xx0 - Midx0 )
 ;

	double  rx1 = 	(  xx1 - Midx1 )
 ;

	double  ry0 = 	(  xy0 - Midy0 )
 ;

	double  ry1 = 	(  xy1 - Midy1 )
 ;

	double  rz0 = 	(  xz0 - Midz0 )
 ;

	double  rz1 = 	(  xz1 - Midz1 )
 ;

	double  dixx0 = 	(  Midx0 - Midx )
 ;

	double  dixx1 = 	(  Midx1 - Midx )
 ;

	double  dixy0 = 	(  Midy0 - Midy )
 ;

	double  dixy1 = 	(  Midy1 - Midy )
 ;

	double  dixz0 = 	(  Midz0 - Midz )
 ;

	double  dixz1 = 	(  Midz1 - Midz )
 ;

	double   f0_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x0)[i] = 0);
}
}((f0_x0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[0] = 	(  	(  (f0_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 )
);
((f0_x0)[1] = 	(  	(  (f0_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x0)[2] = 	(  	(  (f0_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[3] = 	(  	(  (f0_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[4] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  (f0_x0)[4] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x0)[i] = 0);
}
}((f1_x0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
);
((f1_x0)[0] = 	(  	(  (f1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
);
((f1_x0)[1] = 	(  	(  (f1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  5.00000000000000000e-01 * rx0 )
);
((f1_x0)[2] = 	(  	(  (f1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  (f1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   if1_x0  [5];
((if1_x0)[0] = 1);
((if1_x0)[1] = 1);
((if1_x0)[3] = 0);
((if1_x0)[4] = 0);
((if1_x0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x0)[0] = 	(  	(  (if1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x0)[1] = 	(  	(  (if1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x0)[2] = 	(  	(  (if1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  (if1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f0_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y0)[i] = 0);
}
}((f0_y0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[0] = 	(  	(  (f0_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 )
);
((f0_y0)[1] = 	(  	(  (f0_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y0)[2] = 	(  	(  (f0_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[3] = 	(  	(  (f0_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[4] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  (f0_y0)[4] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y0)[i] = 0);
}
}((f1_y0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
);
((f1_y0)[0] = 	(  	(  (f1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
);
((f1_y0)[1] = 	(  	(  (f1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  5.00000000000000000e-01 * ry0 )
);
((f1_y0)[2] = 	(  	(  (f1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  (f1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   if1_y0  [5];
((if1_y0)[0] = 1);
((if1_y0)[1] = 1);
((if1_y0)[3] = 0);
((if1_y0)[4] = 0);
((if1_y0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y0)[0] = 	(  	(  (if1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y0)[1] = 	(  	(  (if1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y0)[2] = 	(  	(  (if1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  (if1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f0_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z0)[i] = 0);
}
}((f0_z0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[0] = 	(  	(  (f0_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 )
);
((f0_z0)[1] = 	(  	(  (f0_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z0)[2] = 	(  	(  (f0_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[3] = 	(  	(  (f0_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[4] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  (f0_z0)[4] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z0)[i] = 0);
}
}((f1_z0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
);
((f1_z0)[0] = 	(  	(  (f1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
);
((f1_z0)[1] = 	(  	(  (f1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  5.00000000000000000e-01 * rz0 )
);
((f1_z0)[2] = 	(  	(  (f1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  (f1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   if1_z0  [5];
((if1_z0)[0] = 1);
((if1_z0)[1] = 1);
((if1_z0)[3] = 0);
((if1_z0)[4] = 0);
((if1_z0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z0)[0] = 	(  	(  (if1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z0)[1] = 	(  	(  (if1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z0)[2] = 	(  	(  (if1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  (if1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f0_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x1)[i] = 0);
}
}((f0_x1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[0] = 	(  	(  (f0_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 )
);
((f0_x1)[1] = 	(  	(  (f0_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x1)[2] = 	(  	(  (f0_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[3] = 	(  	(  (f0_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[4] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  (f0_x1)[4] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x1)[i] = 0);
}
}((f1_x1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((f1_x1)[0] = 	(  	(  (f1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((f1_x1)[1] = 	(  	(  (f1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  5.00000000000000000e-01 * rx1 )
);
((f1_x1)[2] = 	(  	(  (f1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  (f1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   if1_x1  [5];
((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_x1)[3] = 0);
((if1_x1)[4] = 0);
((if1_x1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x1)[0] = 	(  	(  (if1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x1)[1] = 	(  	(  (if1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x1)[2] = 	(  	(  (if1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  (if1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f0_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y1)[i] = 0);
}
}((f0_y1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[0] = 	(  	(  (f0_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 )
);
((f0_y1)[1] = 	(  	(  (f0_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y1)[2] = 	(  	(  (f0_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[3] = 	(  	(  (f0_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[4] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  (f0_y1)[4] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y1)[i] = 0);
}
}((f1_y1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((f1_y1)[0] = 	(  	(  (f1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((f1_y1)[1] = 	(  	(  (f1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  5.00000000000000000e-01 * ry1 )
);
((f1_y1)[2] = 	(  	(  (f1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  (f1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   if1_y1  [5];
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_y1)[3] = 0);
((if1_y1)[4] = 0);
((if1_y1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y1)[0] = 	(  	(  (if1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y1)[1] = 	(  	(  (if1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y1)[2] = 	(  	(  (if1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  (if1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f0_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z1)[i] = 0);
}
}((f0_z1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[0] = 	(  	(  (f0_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 )
);
((f0_z1)[1] = 	(  	(  (f0_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z1)[2] = 	(  	(  (f0_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[3] = 	(  	(  (f0_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[4] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  (f0_z1)[4] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   f1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z1)[i] = 0);
}
}((f1_z1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((f1_z1)[0] = 	(  	(  (f1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((f1_z1)[1] = 	(  	(  (f1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  5.00000000000000000e-01 * rz1 )
);
((f1_z1)[2] = 	(  	(  (f1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  (f1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   if1_z1  [5];
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((if1_z1)[3] = 0);
((if1_z1)[4] = 0);
((if1_z1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z1)[0] = 	(  	(  (if1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z1)[1] = 	(  	(  (if1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z1)[2] = 	(  	(  (if1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  (if1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double  AllEx = 0 ;

	double  AllEy = 0 ;

	double  AllEz = 0 ;

{
	long  idz ;

	for ((idz = 0) ; 	(  idz < 5 )
 ; (idz = 	(  idz + 1 )
))
	{
{
	long  idy ;

	for ((idy = 0) ; 	(  idy < 5 )
 ; (idy = 	(  idy + 1 )
))
	{
{
	long  idx ;

	for ((idx = 0) ; 	(  idx < 4 )
 ; (idx = 	(  idx + 1 )
))
	{
(AllEx = 	(  AllEx + 	(  	(  (shE0)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_x1)[idx] * 	(  (f0_y1)[idy] * (f0_z1)[idz] )
 )
 )
 )
);
(AllEy = 	(  AllEy + 	(  	(  (shE0)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_y1)[idx] * 	(  (f0_z1)[idy] * (f0_x1)[idz] )
 )
 )
 )
);
(AllEz = 	(  AllEz + 	(  	(  (shE0)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_z1)[idx] * 	(  (f0_x1)[idy] * (f0_y1)[idz] )
 )
 )
 )
);
}
}}
}}
}	double  allincfvx ;

	double  allincfvy ;

	double  allincfvz ;

(allincfvx = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEx )
 )
);
(allincfvy = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEy )
 )
);
(allincfvz = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEz )
 )
);
	double  DT = Deltat ;

{
	double  x0 ;

(x0 = 	(  xx0 + XO )
);
	double  y0 = 	(  xy0 + YO )
 ;

	double  z0 = 	(  	(  xz0 + ZO )
 - zmid )
 ;

	double  x1 = 	(  xx1 + XO )
 ;

	double  y1 = 	(  xy1 + YO )
 ;

	double  z1 = 	(  	(  xz1 + ZO )
 - zmid )
 ;

	double  mzero = 0.00000000000000000e+00 ;

	double  iBx = 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z0)[xyzz] * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 + mzero )
 ;

	double  x2 = 	(  	(  	(  -1.00000000000000000e+00 * x0 )
 + 	(  2.00000000000000000e+00 * x1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvx + 	(  -1.00000000000000000e+00 * iBx )
 )
 )
 )
 )
 )
 ;

	double  rx2 = 	(  	(  x2 - XO )
 - 	floor ( 	(  x2 - XO )
 )
 )
 ;

	double  dixx2 = 	(  	floor ( 	(  x2 - XO )
 )
 - Midx )
 ;

	double   f0_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x2)[i] = 0);
}
}((f0_x2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[0] = 	(  	(  (f0_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 )
);
((f0_x2)[1] = 	(  	(  (f0_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x2)[2] = 	(  	(  (f0_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[3] = 	(  	(  (f0_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[4] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  (f0_x2)[4] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   f1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x2)[i] = 0);
}
}((f1_x2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
((f1_x2)[0] = 	(  	(  (f1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
);
((f1_x2)[1] = 	(  	(  (f1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  5.00000000000000000e-01 * rx2 )
);
((f1_x2)[2] = 	(  	(  (f1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  (f1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   if1_x2  [5];
((if1_x2)[0] = 1);
((if1_x2)[1] = 1);
((if1_x2)[3] = 0);
((if1_x2)[4] = 0);
((if1_x2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x2)[0] = 	(  	(  (if1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x2)[1] = 	(  	(  (if1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x2)[2] = 	(  	(  (if1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  (if1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double  iBy = 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  0.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x1)[xyzx] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z1)[xyzz] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 ;

	double  y2 = 	(  	(  	(  -1.00000000000000000e+00 * y0 )
 + 	(  2.00000000000000000e+00 * y1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvy + 	(  -1.00000000000000000e+00 * iBy )
 )
 )
 )
 )
 )
 ;

	double  ry2 = 	(  	(  y2 - YO )
 - 	floor ( 	(  y2 - YO )
 )
 )
 ;

	double  dixy2 = 	(  	floor ( 	(  y2 - YO )
 )
 - Midy )
 ;

	double   f0_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y2)[i] = 0);
}
}((f0_y2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[0] = 	(  	(  (f0_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 )
);
((f0_y2)[1] = 	(  	(  (f0_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y2)[2] = 	(  	(  (f0_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[3] = 	(  	(  (f0_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[4] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  (f0_y2)[4] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   f1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y2)[i] = 0);
}
}((f1_y2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
((f1_y2)[0] = 	(  	(  (f1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
);
((f1_y2)[1] = 	(  	(  (f1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  5.00000000000000000e-01 * ry2 )
);
((f1_y2)[2] = 	(  	(  (f1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  (f1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   if1_y2  [5];
((if1_y2)[0] = 1);
((if1_y2)[1] = 1);
((if1_y2)[3] = 0);
((if1_y2)[4] = 0);
((if1_y2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y2)[0] = 	(  	(  (if1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y2)[1] = 	(  	(  (if1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y2)[2] = 	(  	(  (if1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  (if1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double  iBz = 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x2)[xyzx] * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 ;

	double  z2 = 	(  	(  	(  -1.00000000000000000e+00 * z0 )
 + 	(  2.00000000000000000e+00 * z1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvz + 	(  -1.00000000000000000e+00 * iBz )
 )
 )
 )
 )
 )
 ;

	double  rz2 = 	(  	(  z2 - 	(  ZO - zmid )
 )
 - 	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 )
 ;

	double  dixz2 = 	(  	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 - Midz )
 ;

	double   f0_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z2)[i] = 0);
}
}((f0_z2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[0] = 	(  	(  (f0_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 )
);
((f0_z2)[1] = 	(  	(  (f0_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z2)[2] = 	(  	(  (f0_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[3] = 	(  	(  (f0_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[4] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  (f0_z2)[4] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   f1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z2)[i] = 0);
}
}((f1_z2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
((f1_z2)[0] = 	(  	(  (f1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
);
((f1_z2)[1] = 	(  	(  (f1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  5.00000000000000000e-01 * rz2 )
);
((f1_z2)[2] = 	(  	(  (f1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  (f1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   if1_z2  [5];
((if1_z2)[0] = 1);
((if1_z2)[1] = 1);
((if1_z2)[3] = 0);
((if1_z2)[4] = 0);
((if1_z2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z2)[0] = 	(  	(  (if1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z2)[1] = 	(  	(  (if1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z2)[2] = 	(  	(  (if1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  (if1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_x1)[xyzx] - (if1_x0)[xyzx] )
 * 	(  (f0_y0)[xyzy] * (f0_z0)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * 	(  (f0_x1)[xyzx] * (f0_z0)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * 	(  (f0_x1)[xyzx] * (f0_y1)[xyzy] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * 	(  (f0_y1)[xyzy] * (f0_z1)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * 	(  (f0_x2)[xyzx] * (f0_z1)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_z2)[xyzz] - (if1_z1)[xyzz] )
 * 	(  (f0_x2)[xyzx] * (f0_y2)[xyzy] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}	double  newvx = 	(  	(  x2 - x1 )
 / DT )
 ;

	double  newvy = 	(  	(  y2 - y1 )
 / DT )
 ;

	double  newvz = 	(  	(  z2 - z1 )
 / DT )
 ;

	double  newxx = 	(  x2 - XO )
 ;

	double  newxy = 	(  y2 - YO )
 ;

	double  newxz = 	(  	(  z2 + zmid )
 - ZO )
 ;

(newxx = 	(  newxx + 5.00000000000000000e-01 )
);
(newxy = 	(  newxy + 5.00000000000000000e-01 )
);
(newxz = 	(  newxz + 5.00000000000000000e-01 )
);
}{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

	if (  	(  cid < load0 )
  ){  
		((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
] = (local_particle_head)[stmpg1]);

	}else{
		0;

	 }

}
}}
0;
}	__syncthreads (  )
;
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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  lgGG817621_1 = 0 ;

	for (0 ; 	(  lgGG817621_1 < 	(  3 * 5 )
 )
 ; (lgGG817621_1 = 	(  lgGG817621_1 + __xlen )
))
	{
	int  ridx = 	(  lgGG817621_1 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  FoutJ + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx] = (	(  shJ0 + total_idx )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;

	}else{
		0;

	 }

	if (  	(  load0 != new_load )
  ){  
		((xyzw)[	(  4 * 	(  	(  __idy * numgrid )
 + allgid )
 )
] = new_load);

	}else{
		0;

	 }

}
}}

#ifdef IDX_LOCAL_XLEN
#undef IDX_LOCAL_XLEN 
#endif
#define IDX_LOCAL_XLEN 32
__global__ void  cuda_slab_midp_nr_Bfield_pushJ_vlo (double *  inoutput ,int *  xyzw ,double *  cu_cache ,int *  cu_xyzw ,int *  xoffset ,int *  yoffset ,int *  zoffset ,double *  fieldE ,double *  fieldB ,double *  fieldB1 ,double *  fieldE1 ,double *  FoutJ ,long  XLEN ,long  YLEN ,long  ZLEN ,int  ovlp ,long  numvec ,int  num_ele ,long  grid_cache_len ,long  cu_cache_length ,double  DELTA_X ,double  DELTA_Y ,double  DELTA_Z ,double  Mass0 ,double  Charge0 ,double  Deltat ,double  Tori_X0 ,double  r0 ,double  MIN_R0 ,double  Q0 ,double  b0 ,double  zmid ){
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

	long  numgrid = 	(  XLEN * 	(  YLEN * ZLEN )
 )
 ;

	long  numallgrid = 	(  	(  XLEN + 	(  ovlp + ovlp )
 )
 * 	(  	(  YLEN + 	(  ovlp + ovlp )
 )
 * 	(  ZLEN + 	(  ovlp + ovlp )
 )
 )
 )
 ;

	long  blk_len = 	(  numallgrid * num_ele )
 ;

	long  blk_len_x = 	(  XLEN + 	(  ovlp + ovlp )
 )
 ;

	long  blk_len_y = 	(  YLEN + 	(  ovlp + ovlp )
 )
 ;

	long  blk_len_z = 	(  ZLEN + 	(  ovlp + ovlp )
 )
 ;

	long  numgrid_cu = 	(  numgrid * numvec )
 ;

	long  grid_base_offset = 	(  __idy * 	(  numgrid * 	(  grid_cache_len * 6 )
 )
 )
 ;

	int  cu_load = (cu_xyzw)[	(  4 * __idy )
] ;

	int  call_sort = 1 ;

	int  cr_allgid = 0 ;

	int  use_local_particle_position = 1 ;

	int  mdx ;

	int  mdy ;

	int  mdz ;

	__shared__ double   shE0  [375];
	__shared__ double   shB0  [375];
	__shared__ double   shB1  [375];
	__shared__ double   shE1  [375];
	__shared__ double   shJ0  [375];
	__shared__ double   Jtmp_shd  [	(  IDX_LOCAL_XLEN / 32 )
];
{
	long  l1 ;

	for ((l1 = 0) ; 	(  l1 < cu_load )
 ; (l1 = 	(  l1 + 1 )
))
	{
	long  load0 = 1 ;

	long  new_load = load0 ;

	const long  global_idy_tmp = __idy ;

(use_local_particle_position = 1);
	if (  load0  ){  
			double  TX0 = Tori_X0 ;

	long  i_idy = __idy ;

	double  XO = (xoffset)[i_idy] ;

	double  YO = (yoffset)[i_idy] ;

	double  ZO = (zoffset)[i_idy] ;

	double  Midx = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[0] )
):(mdx)) ;

	double  Midy = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[1] )
):(mdy)) ;

	double  Midz = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[2] )
):(mdz)) ;

	if (  	(  Midx < 0 )
  ){  
		(Midx = 0);

	}else{
		0;

	 }

	if (  	(  Midy < 0 )
  ){  
		(Midy = 0);

	}else{
		0;

	 }

	if (  	(  Midz < 0 )
  ){  
		(Midz = 0);

	}else{
		0;

	 }

	if (  	(  Midx > 	(  XLEN - 1 )
 )
  ){  
		(Midx = 	(  XLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midy > 	(  YLEN - 1 )
 )
  ){  
		(Midy = 	(  YLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midz > 	(  ZLEN - 1 )
 )
  ){  
		(Midz = 	(  ZLEN - 1 )
);

	}else{
		0;

	 }

	int  iMidx = Midx ;

	int  iMidy = Midy ;

	int  iMidz = Midz ;

	int  Bidx = 	(  Midx - 1 )
 ;

	int  Bidy = 	(  Midy - 1 )
 ;

	int  Bidz = 	(  Midz - 1 )
 ;

	int  bBidx = 	(  Midx - 2 )
 ;

	int  bBidy = 	(  Midy - 2 )
 ;

	int  bBidz = 	(  Midz - 2 )
 ;

	double  QE_MASS = 	(  Charge0 / Mass0 )
 ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  MYGEN1253 = 0 ;

	for (0 ; 	(  MYGEN1253 < 	(  3 * 5 )
 )
 ; (MYGEN1253 = 	(  MYGEN1253 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1253 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE1 + total_idx )
)[ridx] = (	(  fieldE1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1255 = 0 ;

	for (0 ; 	(  MYGEN1255 < 	(  3 * 5 )
 )
 ; (MYGEN1255 = 	(  MYGEN1255 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1255 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE0 + total_idx )
)[ridx] = (	(  fieldE + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1257 = 0 ;

	for (0 ; 	(  MYGEN1257 < 	(  3 * 5 )
 )
 ; (MYGEN1257 = 	(  MYGEN1257 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1257 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB0 + total_idx )
)[ridx] = (	(  fieldB + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1259 = 0 ;

	for (0 ; 	(  MYGEN1259 < 	(  3 * 5 )
 )
 ; (MYGEN1259 = 	(  MYGEN1259 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1259 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB1 + total_idx )
)[ridx] = (	(  fieldB1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1261 = 0 ;

	for (0 ; 	(  MYGEN1261 < 	(  3 * 5 )
 )
 ; (MYGEN1261 = 	(  MYGEN1261 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1261 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shJ0 + total_idx )
)[ridx] = (	(  FoutJ + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;
{
	int  g_inner ;

	for ((g_inner = 0) ; 	(  g_inner < load0 )
 ; (g_inner = 	(  g_inner + __xlen )
))
	{
	double  simd_mask = 1 ;

	int  g = 	(  g_inner + __idx )
 ;

	int  _gen_long_for_opt_loop_already_idx_0 = 	(  g >= load0 )
 ;

	double   local_particle_head  [6];
{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

((local_particle_head)[stmpg1] = ((	(  cid < load0 )
)?((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
]):((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  g_inner * 6 )
 )
])));
}
}	double  xx1 = (local_particle_head)[0] ;

	double  xy1 = (local_particle_head)[1] ;

	double  xz1 = (local_particle_head)[2] ;

	double  vx0 = (local_particle_head)[3] ;

	double  vy0 = (local_particle_head)[4] ;

	double  vz0 = (local_particle_head)[5] ;

(xx1 = 	(  xx1 + -5.00000000000000000e-01 )
);
(xy1 = 	(  xy1 + -5.00000000000000000e-01 )
);
(xz1 = 	(  xz1 + -5.00000000000000000e-01 )
);
	double  rx = 	(  xx1 - Midx )
 ;

	double  ry = 	(  xy1 - Midy )
 ;

	double  rz = 	(  xz1 - Midz )
 ;

	double  xx0 = 	(  xx1 - 	(  Deltat * vx0 )
 )
 ;

	double  xy0 = 	(  xy1 - 	(  Deltat * vy0 )
 )
 ;

	double  xz0 = 	(  xz1 - 	(  Deltat * vz0 )
 )
 ;

	double  Midx0 = 	floor ( xx0 )
 ;

	double  Midx1 = 	floor ( xx1 )
 ;

	double  Midy0 = 	floor ( xy0 )
 ;

	double  Midy1 = 	floor ( xy1 )
 ;

	double  Midz0 = 	floor ( xz0 )
 ;

	double  Midz1 = 	floor ( xz1 )
 ;

	double  rx0 = 	(  xx0 - Midx0 )
 ;

	double  rx1 = 	(  xx1 - Midx1 )
 ;

	double  ry0 = 	(  xy0 - Midy0 )
 ;

	double  ry1 = 	(  xy1 - Midy1 )
 ;

	double  rz0 = 	(  xz0 - Midz0 )
 ;

	double  rz1 = 	(  xz1 - Midz1 )
 ;

	double  dixx0 = 	(  Midx0 - Midx )
 ;

	double  dixx1 = 	(  Midx1 - Midx )
 ;

	double  dixy0 = 	(  Midy0 - Midy )
 ;

	double  dixy1 = 	(  Midy1 - Midy )
 ;

	double  dixz0 = 	(  Midz0 - Midz )
 ;

	double  dixz1 = 	(  Midz1 - Midz )
 ;

	double   f0_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x0)[i] = 0);
}
}((f0_x0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[0] = 	(  	(  (f0_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 )
);
((f0_x0)[1] = 	(  	(  (f0_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x0)[2] = 	(  	(  (f0_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[3] = 	(  	(  (f0_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[4] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  (f0_x0)[4] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x0)[i] = 0);
}
}((f1_x0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
);
((f1_x0)[0] = 	(  	(  (f1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
);
((f1_x0)[1] = 	(  	(  (f1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  5.00000000000000000e-01 * rx0 )
);
((f1_x0)[2] = 	(  	(  (f1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  (f1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   if1_x0  [5];
((if1_x0)[0] = 1);
((if1_x0)[1] = 1);
((if1_x0)[3] = 0);
((if1_x0)[4] = 0);
((if1_x0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x0)[0] = 	(  	(  (if1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x0)[1] = 	(  	(  (if1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x0)[2] = 	(  	(  (if1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  (if1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f0_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y0)[i] = 0);
}
}((f0_y0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[0] = 	(  	(  (f0_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 )
);
((f0_y0)[1] = 	(  	(  (f0_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y0)[2] = 	(  	(  (f0_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[3] = 	(  	(  (f0_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[4] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  (f0_y0)[4] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y0)[i] = 0);
}
}((f1_y0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
);
((f1_y0)[0] = 	(  	(  (f1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
);
((f1_y0)[1] = 	(  	(  (f1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  5.00000000000000000e-01 * ry0 )
);
((f1_y0)[2] = 	(  	(  (f1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  (f1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   if1_y0  [5];
((if1_y0)[0] = 1);
((if1_y0)[1] = 1);
((if1_y0)[3] = 0);
((if1_y0)[4] = 0);
((if1_y0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y0)[0] = 	(  	(  (if1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y0)[1] = 	(  	(  (if1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y0)[2] = 	(  	(  (if1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  (if1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f0_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z0)[i] = 0);
}
}((f0_z0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[0] = 	(  	(  (f0_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 )
);
((f0_z0)[1] = 	(  	(  (f0_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z0)[2] = 	(  	(  (f0_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[3] = 	(  	(  (f0_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[4] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  (f0_z0)[4] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z0)[i] = 0);
}
}((f1_z0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
);
((f1_z0)[0] = 	(  	(  (f1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
);
((f1_z0)[1] = 	(  	(  (f1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  5.00000000000000000e-01 * rz0 )
);
((f1_z0)[2] = 	(  	(  (f1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  (f1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   if1_z0  [5];
((if1_z0)[0] = 1);
((if1_z0)[1] = 1);
((if1_z0)[3] = 0);
((if1_z0)[4] = 0);
((if1_z0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z0)[0] = 	(  	(  (if1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z0)[1] = 	(  	(  (if1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z0)[2] = 	(  	(  (if1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  (if1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f0_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x1)[i] = 0);
}
}((f0_x1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[0] = 	(  	(  (f0_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 )
);
((f0_x1)[1] = 	(  	(  (f0_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x1)[2] = 	(  	(  (f0_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[3] = 	(  	(  (f0_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[4] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  (f0_x1)[4] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x1)[i] = 0);
}
}((f1_x1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((f1_x1)[0] = 	(  	(  (f1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((f1_x1)[1] = 	(  	(  (f1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  5.00000000000000000e-01 * rx1 )
);
((f1_x1)[2] = 	(  	(  (f1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  (f1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   if1_x1  [5];
((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_x1)[3] = 0);
((if1_x1)[4] = 0);
((if1_x1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x1)[0] = 	(  	(  (if1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x1)[1] = 	(  	(  (if1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x1)[2] = 	(  	(  (if1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  (if1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f0_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y1)[i] = 0);
}
}((f0_y1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[0] = 	(  	(  (f0_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 )
);
((f0_y1)[1] = 	(  	(  (f0_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y1)[2] = 	(  	(  (f0_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[3] = 	(  	(  (f0_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[4] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  (f0_y1)[4] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y1)[i] = 0);
}
}((f1_y1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((f1_y1)[0] = 	(  	(  (f1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((f1_y1)[1] = 	(  	(  (f1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  5.00000000000000000e-01 * ry1 )
);
((f1_y1)[2] = 	(  	(  (f1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  (f1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   if1_y1  [5];
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_y1)[3] = 0);
((if1_y1)[4] = 0);
((if1_y1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y1)[0] = 	(  	(  (if1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y1)[1] = 	(  	(  (if1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y1)[2] = 	(  	(  (if1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  (if1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f0_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z1)[i] = 0);
}
}((f0_z1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[0] = 	(  	(  (f0_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 )
);
((f0_z1)[1] = 	(  	(  (f0_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z1)[2] = 	(  	(  (f0_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[3] = 	(  	(  (f0_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[4] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  (f0_z1)[4] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   f1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z1)[i] = 0);
}
}((f1_z1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((f1_z1)[0] = 	(  	(  (f1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((f1_z1)[1] = 	(  	(  (f1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  5.00000000000000000e-01 * rz1 )
);
((f1_z1)[2] = 	(  	(  (f1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  (f1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   if1_z1  [5];
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((if1_z1)[3] = 0);
((if1_z1)[4] = 0);
((if1_z1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z1)[0] = 	(  	(  (if1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z1)[1] = 	(  	(  (if1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z1)[2] = 	(  	(  (if1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  (if1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double  AllEx = 0 ;

	double  AllEy = 0 ;

	double  AllEz = 0 ;

{
	long  idz ;

	for ((idz = 0) ; 	(  idz < 5 )
 ; (idz = 	(  idz + 1 )
))
	{
{
	long  idy ;

	for ((idy = 0) ; 	(  idy < 5 )
 ; (idy = 	(  idy + 1 )
))
	{
{
	long  idx ;

	for ((idx = 0) ; 	(  idx < 4 )
 ; (idx = 	(  idx + 1 )
))
	{
(AllEx = 	(  AllEx + 	(  	(  (shE0)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_x1)[idx] * 	(  (f0_y1)[idy] * (f0_z1)[idz] )
 )
 )
 )
);
(AllEy = 	(  AllEy + 	(  	(  (shE0)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_y1)[idx] * 	(  (f0_z1)[idy] * (f0_x1)[idz] )
 )
 )
 )
);
(AllEz = 	(  AllEz + 	(  	(  (shE0)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_z1)[idx] * 	(  (f0_x1)[idy] * (f0_y1)[idz] )
 )
 )
 )
);
}
}}
}}
}	double  allincfvx ;

	double  allincfvy ;

	double  allincfvz ;

(allincfvx = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEx )
 )
);
(allincfvy = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEy )
 )
);
(allincfvz = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEz )
 )
);
	double  DT = Deltat ;

{
	double  x0 ;

(x0 = 	(  xx0 + XO )
);
	double  y0 = 	(  xy0 + YO )
 ;

	double  z0 = 	(  	(  xz0 + ZO )
 - zmid )
 ;

	double  x1 = 	(  xx1 + XO )
 ;

	double  y1 = 	(  xy1 + YO )
 ;

	double  z1 = 	(  	(  xz1 + ZO )
 - zmid )
 ;

	double  mzero = 0.00000000000000000e+00 ;

	double  iBx = 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z0)[xyzz] * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 + mzero )
 ;

	double  x2 = 	(  	(  	(  -1.00000000000000000e+00 * x0 )
 + 	(  2.00000000000000000e+00 * x1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvx + 	(  -1.00000000000000000e+00 * iBx )
 )
 )
 )
 )
 )
 ;

	double  rx2 = 	(  	(  x2 - XO )
 - 	floor ( 	(  x2 - XO )
 )
 )
 ;

	double  dixx2 = 	(  	floor ( 	(  x2 - XO )
 )
 - Midx )
 ;

	double   f0_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x2)[i] = 0);
}
}((f0_x2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[0] = 	(  	(  (f0_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 )
);
((f0_x2)[1] = 	(  	(  (f0_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x2)[2] = 	(  	(  (f0_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[3] = 	(  	(  (f0_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[4] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  (f0_x2)[4] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   f1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x2)[i] = 0);
}
}((f1_x2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
((f1_x2)[0] = 	(  	(  (f1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
);
((f1_x2)[1] = 	(  	(  (f1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  5.00000000000000000e-01 * rx2 )
);
((f1_x2)[2] = 	(  	(  (f1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  (f1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   if1_x2  [5];
((if1_x2)[0] = 1);
((if1_x2)[1] = 1);
((if1_x2)[3] = 0);
((if1_x2)[4] = 0);
((if1_x2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x2)[0] = 	(  	(  (if1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x2)[1] = 	(  	(  (if1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x2)[2] = 	(  	(  (if1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  (if1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double  iBy = 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  0.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x1)[xyzx] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z1)[xyzz] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 ;

	double  y2 = 	(  	(  	(  -1.00000000000000000e+00 * y0 )
 + 	(  2.00000000000000000e+00 * y1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvy + 	(  -1.00000000000000000e+00 * iBy )
 )
 )
 )
 )
 )
 ;

	double  ry2 = 	(  	(  y2 - YO )
 - 	floor ( 	(  y2 - YO )
 )
 )
 ;

	double  dixy2 = 	(  	floor ( 	(  y2 - YO )
 )
 - Midy )
 ;

	double   f0_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y2)[i] = 0);
}
}((f0_y2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[0] = 	(  	(  (f0_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 )
);
((f0_y2)[1] = 	(  	(  (f0_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y2)[2] = 	(  	(  (f0_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[3] = 	(  	(  (f0_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[4] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  (f0_y2)[4] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   f1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y2)[i] = 0);
}
}((f1_y2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
((f1_y2)[0] = 	(  	(  (f1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
);
((f1_y2)[1] = 	(  	(  (f1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  5.00000000000000000e-01 * ry2 )
);
((f1_y2)[2] = 	(  	(  (f1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  (f1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   if1_y2  [5];
((if1_y2)[0] = 1);
((if1_y2)[1] = 1);
((if1_y2)[3] = 0);
((if1_y2)[4] = 0);
((if1_y2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y2)[0] = 	(  	(  (if1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y2)[1] = 	(  	(  (if1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y2)[2] = 	(  	(  (if1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  (if1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double  iBz = 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x2)[xyzx] * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 ;

	double  z2 = 	(  	(  	(  -1.00000000000000000e+00 * z0 )
 + 	(  2.00000000000000000e+00 * z1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvz + 	(  -1.00000000000000000e+00 * iBz )
 )
 )
 )
 )
 )
 ;

	double  rz2 = 	(  	(  z2 - 	(  ZO - zmid )
 )
 - 	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 )
 ;

	double  dixz2 = 	(  	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 - Midz )
 ;

	double   f0_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z2)[i] = 0);
}
}((f0_z2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[0] = 	(  	(  (f0_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 )
);
((f0_z2)[1] = 	(  	(  (f0_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z2)[2] = 	(  	(  (f0_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[3] = 	(  	(  (f0_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[4] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  (f0_z2)[4] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   f1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z2)[i] = 0);
}
}((f1_z2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
((f1_z2)[0] = 	(  	(  (f1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
);
((f1_z2)[1] = 	(  	(  (f1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  5.00000000000000000e-01 * rz2 )
);
((f1_z2)[2] = 	(  	(  (f1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  (f1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   if1_z2  [5];
((if1_z2)[0] = 1);
((if1_z2)[1] = 1);
((if1_z2)[3] = 0);
((if1_z2)[4] = 0);
((if1_z2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z2)[0] = 	(  	(  (if1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z2)[1] = 	(  	(  (if1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z2)[2] = 	(  	(  (if1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  (if1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_x1)[xyzx] - (if1_x0)[xyzx] )
 * 	(  (f0_y0)[xyzy] * (f0_z0)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * 	(  (f0_x1)[xyzx] * (f0_z0)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * 	(  (f0_x1)[xyzx] * (f0_y1)[xyzy] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * 	(  (f0_y1)[xyzy] * (f0_z1)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * 	(  (f0_x2)[xyzx] * (f0_z1)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_z2)[xyzz] - (if1_z1)[xyzz] )
 * 	(  (f0_x2)[xyzx] * (f0_y2)[xyzy] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}	double  newvx = 	(  	(  x2 - x1 )
 / DT )
 ;

	double  newvy = 	(  	(  y2 - y1 )
 / DT )
 ;

	double  newvz = 	(  	(  z2 - z1 )
 / DT )
 ;

	double  newxx = 	(  x2 - XO )
 ;

	double  newxy = 	(  y2 - YO )
 ;

	double  newxz = 	(  	(  z2 + zmid )
 - ZO )
 ;

(newxx = 	(  newxx + 5.00000000000000000e-01 )
);
(newxy = 	(  newxy + 5.00000000000000000e-01 )
);
(newxz = 	(  newxz + 5.00000000000000000e-01 )
);
((local_particle_head)[0] = newxx);
((local_particle_head)[1] = newxy);
((local_particle_head)[2] = newxz);
((local_particle_head)[3] = newvx);
((local_particle_head)[4] = newvy);
((local_particle_head)[5] = newvz);
}{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

	if (  	(  cid < load0 )
  ){  
		((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
] = (local_particle_head)[stmpg1]);

	}else{
		0;

	 }

}
}}
0;
}	__syncthreads (  )
;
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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  lgGG817621_1 = 0 ;

	for (0 ; 	(  lgGG817621_1 < 	(  3 * 5 )
 )
 ; (lgGG817621_1 = 	(  lgGG817621_1 + __xlen )
))
	{
	int  ridx = 	(  lgGG817621_1 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  FoutJ + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx] = (	(  shJ0 + total_idx )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;

	}else{
		0;

	 }

}
}{
	long  allgid ;

	for ((allgid = 0) ; 	(  allgid < numgrid )
 ; (allgid = 	(  allgid + 1 )
))
	{
	int  new_load_tmp = (xyzw)[	(  4 * 	(  	(  __idy * numgrid )
 + allgid )
 )
] ;

	long  c_gid = allgid ;

(cr_allgid = allgid);
(use_local_particle_position = 0);
(mdx = 	(  c_gid % XLEN )
);
(mdy = 	(  	(  c_gid / XLEN )
 % YLEN )
);
(mdz = 	(  c_gid / 	(  XLEN * YLEN )
 )
);
	int  load0 = new_load_tmp ;

	int  new_load = new_load_tmp ;

	const long  global_idy_tmp = __idy ;

	if (  load0  ){  
			double  TX0 = Tori_X0 ;

	long  i_idy = __idy ;

	double  XO = (xoffset)[i_idy] ;

	double  YO = (yoffset)[i_idy] ;

	double  ZO = (zoffset)[i_idy] ;

	double  Midx = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[0] )
):(mdx)) ;

	double  Midy = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[1] )
):(mdy)) ;

	double  Midz = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[2] )
):(mdz)) ;

	if (  	(  Midx < 0 )
  ){  
		(Midx = 0);

	}else{
		0;

	 }

	if (  	(  Midy < 0 )
  ){  
		(Midy = 0);

	}else{
		0;

	 }

	if (  	(  Midz < 0 )
  ){  
		(Midz = 0);

	}else{
		0;

	 }

	if (  	(  Midx > 	(  XLEN - 1 )
 )
  ){  
		(Midx = 	(  XLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midy > 	(  YLEN - 1 )
 )
  ){  
		(Midy = 	(  YLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midz > 	(  ZLEN - 1 )
 )
  ){  
		(Midz = 	(  ZLEN - 1 )
);

	}else{
		0;

	 }

	int  iMidx = Midx ;

	int  iMidy = Midy ;

	int  iMidz = Midz ;

	int  Bidx = 	(  Midx - 1 )
 ;

	int  Bidy = 	(  Midy - 1 )
 ;

	int  Bidz = 	(  Midz - 1 )
 ;

	int  bBidx = 	(  Midx - 2 )
 ;

	int  bBidy = 	(  Midy - 2 )
 ;

	int  bBidz = 	(  Midz - 2 )
 ;

	double  QE_MASS = 	(  Charge0 / Mass0 )
 ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  MYGEN1264 = 0 ;

	for (0 ; 	(  MYGEN1264 < 	(  3 * 5 )
 )
 ; (MYGEN1264 = 	(  MYGEN1264 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1264 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE1 + total_idx )
)[ridx] = (	(  fieldE1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1266 = 0 ;

	for (0 ; 	(  MYGEN1266 < 	(  3 * 5 )
 )
 ; (MYGEN1266 = 	(  MYGEN1266 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1266 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE0 + total_idx )
)[ridx] = (	(  fieldE + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1268 = 0 ;

	for (0 ; 	(  MYGEN1268 < 	(  3 * 5 )
 )
 ; (MYGEN1268 = 	(  MYGEN1268 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1268 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB0 + total_idx )
)[ridx] = (	(  fieldB + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1270 = 0 ;

	for (0 ; 	(  MYGEN1270 < 	(  3 * 5 )
 )
 ; (MYGEN1270 = 	(  MYGEN1270 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1270 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB1 + total_idx )
)[ridx] = (	(  fieldB1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1272 = 0 ;

	for (0 ; 	(  MYGEN1272 < 	(  3 * 5 )
 )
 ; (MYGEN1272 = 	(  MYGEN1272 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1272 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shJ0 + total_idx )
)[ridx] = (	(  FoutJ + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;
{
	int  g_inner ;

	for ((g_inner = 0) ; 	(  g_inner < load0 )
 ; (g_inner = 	(  g_inner + __xlen )
))
	{
	double  simd_mask = 1 ;

	int  g = 	(  g_inner + __idx )
 ;

	int  _gen_long_for_opt_loop_already_idx_0 = 	(  g >= load0 )
 ;

	double   local_particle_head  [6];
{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

((local_particle_head)[stmpg1] = ((	(  cid < load0 )
)?((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
]):((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  g_inner * 6 )
 )
])));
}
}	double  xx1 = (local_particle_head)[0] ;

	double  xy1 = (local_particle_head)[1] ;

	double  xz1 = (local_particle_head)[2] ;

	double  vx0 = (local_particle_head)[3] ;

	double  vy0 = (local_particle_head)[4] ;

	double  vz0 = (local_particle_head)[5] ;

(xx1 = 	(  xx1 + -5.00000000000000000e-01 )
);
(xy1 = 	(  xy1 + -5.00000000000000000e-01 )
);
(xz1 = 	(  xz1 + -5.00000000000000000e-01 )
);
	double  rx = 	(  xx1 - Midx )
 ;

	double  ry = 	(  xy1 - Midy )
 ;

	double  rz = 	(  xz1 - Midz )
 ;

	double  xx0 = 	(  xx1 - 	(  Deltat * vx0 )
 )
 ;

	double  xy0 = 	(  xy1 - 	(  Deltat * vy0 )
 )
 ;

	double  xz0 = 	(  xz1 - 	(  Deltat * vz0 )
 )
 ;

	double  Midx0 = 	floor ( xx0 )
 ;

	double  Midx1 = 	floor ( xx1 )
 ;

	double  Midy0 = 	floor ( xy0 )
 ;

	double  Midy1 = 	floor ( xy1 )
 ;

	double  Midz0 = 	floor ( xz0 )
 ;

	double  Midz1 = 	floor ( xz1 )
 ;

	double  rx0 = 	(  xx0 - Midx0 )
 ;

	double  rx1 = 	(  xx1 - Midx1 )
 ;

	double  ry0 = 	(  xy0 - Midy0 )
 ;

	double  ry1 = 	(  xy1 - Midy1 )
 ;

	double  rz0 = 	(  xz0 - Midz0 )
 ;

	double  rz1 = 	(  xz1 - Midz1 )
 ;

	double  dixx0 = 	(  Midx0 - Midx )
 ;

	double  dixx1 = 	(  Midx1 - Midx )
 ;

	double  dixy0 = 	(  Midy0 - Midy )
 ;

	double  dixy1 = 	(  Midy1 - Midy )
 ;

	double  dixz0 = 	(  Midz0 - Midz )
 ;

	double  dixz1 = 	(  Midz1 - Midz )
 ;

	double   f0_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x0)[i] = 0);
}
}((f0_x0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[0] = 	(  	(  (f0_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 )
);
((f0_x0)[1] = 	(  	(  (f0_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x0)[2] = 	(  	(  (f0_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[3] = 	(  	(  (f0_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[4] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  (f0_x0)[4] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x0)[i] = 0);
}
}((f1_x0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
);
((f1_x0)[0] = 	(  	(  (f1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
);
((f1_x0)[1] = 	(  	(  (f1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  5.00000000000000000e-01 * rx0 )
);
((f1_x0)[2] = 	(  	(  (f1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  (f1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   if1_x0  [5];
((if1_x0)[0] = 1);
((if1_x0)[1] = 1);
((if1_x0)[3] = 0);
((if1_x0)[4] = 0);
((if1_x0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x0)[0] = 	(  	(  (if1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x0)[1] = 	(  	(  (if1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x0)[2] = 	(  	(  (if1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  (if1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f0_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y0)[i] = 0);
}
}((f0_y0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[0] = 	(  	(  (f0_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 )
);
((f0_y0)[1] = 	(  	(  (f0_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y0)[2] = 	(  	(  (f0_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[3] = 	(  	(  (f0_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[4] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  (f0_y0)[4] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y0)[i] = 0);
}
}((f1_y0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
);
((f1_y0)[0] = 	(  	(  (f1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
);
((f1_y0)[1] = 	(  	(  (f1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  5.00000000000000000e-01 * ry0 )
);
((f1_y0)[2] = 	(  	(  (f1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  (f1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   if1_y0  [5];
((if1_y0)[0] = 1);
((if1_y0)[1] = 1);
((if1_y0)[3] = 0);
((if1_y0)[4] = 0);
((if1_y0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y0)[0] = 	(  	(  (if1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y0)[1] = 	(  	(  (if1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y0)[2] = 	(  	(  (if1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  (if1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f0_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z0)[i] = 0);
}
}((f0_z0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[0] = 	(  	(  (f0_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 )
);
((f0_z0)[1] = 	(  	(  (f0_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z0)[2] = 	(  	(  (f0_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[3] = 	(  	(  (f0_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[4] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  (f0_z0)[4] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z0)[i] = 0);
}
}((f1_z0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
);
((f1_z0)[0] = 	(  	(  (f1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
);
((f1_z0)[1] = 	(  	(  (f1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  5.00000000000000000e-01 * rz0 )
);
((f1_z0)[2] = 	(  	(  (f1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  (f1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   if1_z0  [5];
((if1_z0)[0] = 1);
((if1_z0)[1] = 1);
((if1_z0)[3] = 0);
((if1_z0)[4] = 0);
((if1_z0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z0)[0] = 	(  	(  (if1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z0)[1] = 	(  	(  (if1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z0)[2] = 	(  	(  (if1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  (if1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f0_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x1)[i] = 0);
}
}((f0_x1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[0] = 	(  	(  (f0_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 )
);
((f0_x1)[1] = 	(  	(  (f0_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x1)[2] = 	(  	(  (f0_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[3] = 	(  	(  (f0_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[4] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  (f0_x1)[4] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x1)[i] = 0);
}
}((f1_x1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((f1_x1)[0] = 	(  	(  (f1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((f1_x1)[1] = 	(  	(  (f1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  5.00000000000000000e-01 * rx1 )
);
((f1_x1)[2] = 	(  	(  (f1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  (f1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   if1_x1  [5];
((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_x1)[3] = 0);
((if1_x1)[4] = 0);
((if1_x1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x1)[0] = 	(  	(  (if1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x1)[1] = 	(  	(  (if1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x1)[2] = 	(  	(  (if1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  (if1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f0_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y1)[i] = 0);
}
}((f0_y1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[0] = 	(  	(  (f0_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 )
);
((f0_y1)[1] = 	(  	(  (f0_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y1)[2] = 	(  	(  (f0_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[3] = 	(  	(  (f0_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[4] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  (f0_y1)[4] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y1)[i] = 0);
}
}((f1_y1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((f1_y1)[0] = 	(  	(  (f1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((f1_y1)[1] = 	(  	(  (f1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  5.00000000000000000e-01 * ry1 )
);
((f1_y1)[2] = 	(  	(  (f1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  (f1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   if1_y1  [5];
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_y1)[3] = 0);
((if1_y1)[4] = 0);
((if1_y1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y1)[0] = 	(  	(  (if1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y1)[1] = 	(  	(  (if1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y1)[2] = 	(  	(  (if1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  (if1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f0_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z1)[i] = 0);
}
}((f0_z1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[0] = 	(  	(  (f0_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 )
);
((f0_z1)[1] = 	(  	(  (f0_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z1)[2] = 	(  	(  (f0_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[3] = 	(  	(  (f0_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[4] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  (f0_z1)[4] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   f1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z1)[i] = 0);
}
}((f1_z1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((f1_z1)[0] = 	(  	(  (f1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((f1_z1)[1] = 	(  	(  (f1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  5.00000000000000000e-01 * rz1 )
);
((f1_z1)[2] = 	(  	(  (f1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  (f1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   if1_z1  [5];
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((if1_z1)[3] = 0);
((if1_z1)[4] = 0);
((if1_z1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z1)[0] = 	(  	(  (if1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z1)[1] = 	(  	(  (if1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z1)[2] = 	(  	(  (if1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  (if1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double  AllEx = 0 ;

	double  AllEy = 0 ;

	double  AllEz = 0 ;

{
	long  idz ;

	for ((idz = 0) ; 	(  idz < 5 )
 ; (idz = 	(  idz + 1 )
))
	{
{
	long  idy ;

	for ((idy = 0) ; 	(  idy < 5 )
 ; (idy = 	(  idy + 1 )
))
	{
{
	long  idx ;

	for ((idx = 0) ; 	(  idx < 4 )
 ; (idx = 	(  idx + 1 )
))
	{
(AllEx = 	(  AllEx + 	(  	(  (shE0)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_x1)[idx] * 	(  (f0_y1)[idy] * (f0_z1)[idz] )
 )
 )
 )
);
(AllEy = 	(  AllEy + 	(  	(  (shE0)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_y1)[idx] * 	(  (f0_z1)[idy] * (f0_x1)[idz] )
 )
 )
 )
);
(AllEz = 	(  AllEz + 	(  	(  (shE0)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_z1)[idx] * 	(  (f0_x1)[idy] * (f0_y1)[idz] )
 )
 )
 )
);
}
}}
}}
}	double  allincfvx ;

	double  allincfvy ;

	double  allincfvz ;

(allincfvx = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEx )
 )
);
(allincfvy = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEy )
 )
);
(allincfvz = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEz )
 )
);
	double  DT = Deltat ;

{
	double  x0 ;

(x0 = 	(  xx0 + XO )
);
	double  y0 = 	(  xy0 + YO )
 ;

	double  z0 = 	(  	(  xz0 + ZO )
 - zmid )
 ;

	double  x1 = 	(  xx1 + XO )
 ;

	double  y1 = 	(  xy1 + YO )
 ;

	double  z1 = 	(  	(  xz1 + ZO )
 - zmid )
 ;

	double  mzero = 0.00000000000000000e+00 ;

	double  iBx = 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z0)[xyzz] * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 + mzero )
 ;

	double  x2 = 	(  	(  	(  -1.00000000000000000e+00 * x0 )
 + 	(  2.00000000000000000e+00 * x1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvx + 	(  -1.00000000000000000e+00 * iBx )
 )
 )
 )
 )
 )
 ;

	double  rx2 = 	(  	(  x2 - XO )
 - 	floor ( 	(  x2 - XO )
 )
 )
 ;

	double  dixx2 = 	(  	floor ( 	(  x2 - XO )
 )
 - Midx )
 ;

	double   f0_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x2)[i] = 0);
}
}((f0_x2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[0] = 	(  	(  (f0_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 )
);
((f0_x2)[1] = 	(  	(  (f0_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x2)[2] = 	(  	(  (f0_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[3] = 	(  	(  (f0_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[4] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  (f0_x2)[4] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   f1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x2)[i] = 0);
}
}((f1_x2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
((f1_x2)[0] = 	(  	(  (f1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
);
((f1_x2)[1] = 	(  	(  (f1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  5.00000000000000000e-01 * rx2 )
);
((f1_x2)[2] = 	(  	(  (f1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  (f1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   if1_x2  [5];
((if1_x2)[0] = 1);
((if1_x2)[1] = 1);
((if1_x2)[3] = 0);
((if1_x2)[4] = 0);
((if1_x2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x2)[0] = 	(  	(  (if1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x2)[1] = 	(  	(  (if1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x2)[2] = 	(  	(  (if1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  (if1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double  iBy = 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  0.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x1)[xyzx] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z1)[xyzz] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 ;

	double  y2 = 	(  	(  	(  -1.00000000000000000e+00 * y0 )
 + 	(  2.00000000000000000e+00 * y1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvy + 	(  -1.00000000000000000e+00 * iBy )
 )
 )
 )
 )
 )
 ;

	double  ry2 = 	(  	(  y2 - YO )
 - 	floor ( 	(  y2 - YO )
 )
 )
 ;

	double  dixy2 = 	(  	floor ( 	(  y2 - YO )
 )
 - Midy )
 ;

	double   f0_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y2)[i] = 0);
}
}((f0_y2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[0] = 	(  	(  (f0_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 )
);
((f0_y2)[1] = 	(  	(  (f0_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y2)[2] = 	(  	(  (f0_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[3] = 	(  	(  (f0_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[4] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  (f0_y2)[4] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   f1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y2)[i] = 0);
}
}((f1_y2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
((f1_y2)[0] = 	(  	(  (f1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
);
((f1_y2)[1] = 	(  	(  (f1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  5.00000000000000000e-01 * ry2 )
);
((f1_y2)[2] = 	(  	(  (f1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  (f1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   if1_y2  [5];
((if1_y2)[0] = 1);
((if1_y2)[1] = 1);
((if1_y2)[3] = 0);
((if1_y2)[4] = 0);
((if1_y2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y2)[0] = 	(  	(  (if1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y2)[1] = 	(  	(  (if1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y2)[2] = 	(  	(  (if1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  (if1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double  iBz = 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x2)[xyzx] * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 ;

	double  z2 = 	(  	(  	(  -1.00000000000000000e+00 * z0 )
 + 	(  2.00000000000000000e+00 * z1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvz + 	(  -1.00000000000000000e+00 * iBz )
 )
 )
 )
 )
 )
 ;

	double  rz2 = 	(  	(  z2 - 	(  ZO - zmid )
 )
 - 	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 )
 ;

	double  dixz2 = 	(  	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 - Midz )
 ;

	double   f0_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z2)[i] = 0);
}
}((f0_z2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[0] = 	(  	(  (f0_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 )
);
((f0_z2)[1] = 	(  	(  (f0_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z2)[2] = 	(  	(  (f0_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[3] = 	(  	(  (f0_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[4] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  (f0_z2)[4] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   f1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z2)[i] = 0);
}
}((f1_z2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
((f1_z2)[0] = 	(  	(  (f1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
);
((f1_z2)[1] = 	(  	(  (f1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  5.00000000000000000e-01 * rz2 )
);
((f1_z2)[2] = 	(  	(  (f1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  (f1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   if1_z2  [5];
((if1_z2)[0] = 1);
((if1_z2)[1] = 1);
((if1_z2)[3] = 0);
((if1_z2)[4] = 0);
((if1_z2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z2)[0] = 	(  	(  (if1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z2)[1] = 	(  	(  (if1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z2)[2] = 	(  	(  (if1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  (if1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_x1)[xyzx] - (if1_x0)[xyzx] )
 * 	(  (f0_y0)[xyzy] * (f0_z0)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * 	(  (f0_x1)[xyzx] * (f0_z0)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * 	(  (f0_x1)[xyzx] * (f0_y1)[xyzy] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * 	(  (f0_y1)[xyzy] * (f0_z1)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * 	(  (f0_x2)[xyzx] * (f0_z1)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_z2)[xyzz] - (if1_z1)[xyzz] )
 * 	(  (f0_x2)[xyzx] * (f0_y2)[xyzy] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}	double  newvx = 	(  	(  x2 - x1 )
 / DT )
 ;

	double  newvy = 	(  	(  y2 - y1 )
 / DT )
 ;

	double  newvz = 	(  	(  z2 - z1 )
 / DT )
 ;

	double  newxx = 	(  x2 - XO )
 ;

	double  newxy = 	(  y2 - YO )
 ;

	double  newxz = 	(  	(  z2 + zmid )
 - ZO )
 ;

(newxx = 	(  newxx + 5.00000000000000000e-01 )
);
(newxy = 	(  newxy + 5.00000000000000000e-01 )
);
(newxz = 	(  newxz + 5.00000000000000000e-01 )
);
((local_particle_head)[0] = newxx);
((local_particle_head)[1] = newxy);
((local_particle_head)[2] = newxz);
((local_particle_head)[3] = newvx);
((local_particle_head)[4] = newvy);
((local_particle_head)[5] = newvz);
}{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

	if (  	(  cid < load0 )
  ){  
		((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
] = (local_particle_head)[stmpg1]);

	}else{
		0;

	 }

}
}}
0;
}	__syncthreads (  )
;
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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  lgGG817621_1 = 0 ;

	for (0 ; 	(  lgGG817621_1 < 	(  3 * 5 )
 )
 ; (lgGG817621_1 = 	(  lgGG817621_1 + __xlen )
))
	{
	int  ridx = 	(  lgGG817621_1 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  FoutJ + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx] = (	(  shJ0 + total_idx )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;

	}else{
		0;

	 }

	if (  	(  load0 != new_load )
  ){  
		((xyzw)[	(  4 * 	(  	(  __idy * numgrid )
 + allgid )
 )
] = new_load);

	}else{
		0;

	 }

}
}}

#ifdef IDX_LOCAL_XLEN
#undef IDX_LOCAL_XLEN 
#endif
#define IDX_LOCAL_XLEN 32
__global__ void  cuda_slab_midp_nr_Bfield_pushJ_nopush_par_vlo (double *  inoutput ,int *  xyzw ,double *  cu_cache ,int *  cu_xyzw ,int *  xoffset ,int *  yoffset ,int *  zoffset ,double *  fieldE ,double *  fieldB ,double *  fieldB1 ,double *  fieldE1 ,double *  FoutJ ,long  XLEN ,long  YLEN ,long  ZLEN ,int  ovlp ,long  numvec ,int  num_ele ,long  grid_cache_len ,long  cu_cache_length ,double  DELTA_X ,double  DELTA_Y ,double  DELTA_Z ,double  Mass0 ,double  Charge0 ,double  Deltat ,double  Tori_X0 ,double  r0 ,double  MIN_R0 ,double  Q0 ,double  b0 ,double  zmid ){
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

	long  numgrid = 	(  XLEN * 	(  YLEN * ZLEN )
 )
 ;

	long  numallgrid = 	(  	(  XLEN + 	(  ovlp + ovlp )
 )
 * 	(  	(  YLEN + 	(  ovlp + ovlp )
 )
 * 	(  ZLEN + 	(  ovlp + ovlp )
 )
 )
 )
 ;

	long  blk_len = 	(  numallgrid * num_ele )
 ;

	long  blk_len_x = 	(  XLEN + 	(  ovlp + ovlp )
 )
 ;

	long  blk_len_y = 	(  YLEN + 	(  ovlp + ovlp )
 )
 ;

	long  blk_len_z = 	(  ZLEN + 	(  ovlp + ovlp )
 )
 ;

	long  numgrid_cu = 	(  numgrid * numvec )
 ;

	long  grid_base_offset = 	(  __idy * 	(  numgrid * 	(  grid_cache_len * 6 )
 )
 )
 ;

	int  cu_load = (cu_xyzw)[	(  4 * __idy )
] ;

	int  call_sort = 1 ;

	int  cr_allgid = 0 ;

	int  use_local_particle_position = 1 ;

	int  mdx ;

	int  mdy ;

	int  mdz ;

	__shared__ double   shE0  [375];
	__shared__ double   shB0  [375];
	__shared__ double   shB1  [375];
	__shared__ double   shE1  [375];
	__shared__ double   shJ0  [375];
	__shared__ double   Jtmp_shd  [	(  IDX_LOCAL_XLEN / 32 )
];
{
	long  l1 ;

	for ((l1 = 0) ; 	(  l1 < cu_load )
 ; (l1 = 	(  l1 + 1 )
))
	{
	long  load0 = 1 ;

	long  new_load = load0 ;

	const long  global_idy_tmp = __idy ;

(use_local_particle_position = 1);
	if (  load0  ){  
			double  TX0 = Tori_X0 ;

	long  i_idy = __idy ;

	double  XO = (xoffset)[i_idy] ;

	double  YO = (yoffset)[i_idy] ;

	double  ZO = (zoffset)[i_idy] ;

	double  Midx = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[0] )
):(mdx)) ;

	double  Midy = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[1] )
):(mdy)) ;

	double  Midz = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[2] )
):(mdz)) ;

	if (  	(  Midx < 0 )
  ){  
		(Midx = 0);

	}else{
		0;

	 }

	if (  	(  Midy < 0 )
  ){  
		(Midy = 0);

	}else{
		0;

	 }

	if (  	(  Midz < 0 )
  ){  
		(Midz = 0);

	}else{
		0;

	 }

	if (  	(  Midx > 	(  XLEN - 1 )
 )
  ){  
		(Midx = 	(  XLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midy > 	(  YLEN - 1 )
 )
  ){  
		(Midy = 	(  YLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midz > 	(  ZLEN - 1 )
 )
  ){  
		(Midz = 	(  ZLEN - 1 )
);

	}else{
		0;

	 }

	int  iMidx = Midx ;

	int  iMidy = Midy ;

	int  iMidz = Midz ;

	int  Bidx = 	(  Midx - 1 )
 ;

	int  Bidy = 	(  Midy - 1 )
 ;

	int  Bidz = 	(  Midz - 1 )
 ;

	int  bBidx = 	(  Midx - 2 )
 ;

	int  bBidy = 	(  Midy - 2 )
 ;

	int  bBidz = 	(  Midz - 2 )
 ;

	double  QE_MASS = 	(  Charge0 / Mass0 )
 ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  MYGEN1275 = 0 ;

	for (0 ; 	(  MYGEN1275 < 	(  3 * 5 )
 )
 ; (MYGEN1275 = 	(  MYGEN1275 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1275 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE1 + total_idx )
)[ridx] = (	(  fieldE1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1277 = 0 ;

	for (0 ; 	(  MYGEN1277 < 	(  3 * 5 )
 )
 ; (MYGEN1277 = 	(  MYGEN1277 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1277 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE0 + total_idx )
)[ridx] = (	(  fieldE + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1279 = 0 ;

	for (0 ; 	(  MYGEN1279 < 	(  3 * 5 )
 )
 ; (MYGEN1279 = 	(  MYGEN1279 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1279 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB0 + total_idx )
)[ridx] = (	(  fieldB + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1281 = 0 ;

	for (0 ; 	(  MYGEN1281 < 	(  3 * 5 )
 )
 ; (MYGEN1281 = 	(  MYGEN1281 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1281 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB1 + total_idx )
)[ridx] = (	(  fieldB1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1283 = 0 ;

	for (0 ; 	(  MYGEN1283 < 	(  3 * 5 )
 )
 ; (MYGEN1283 = 	(  MYGEN1283 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1283 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shJ0 + total_idx )
)[ridx] = (	(  FoutJ + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;
{
	int  g_inner ;

	for ((g_inner = 0) ; 	(  g_inner < load0 )
 ; (g_inner = 	(  g_inner + __xlen )
))
	{
	double  simd_mask = 1 ;

	int  g = 	(  g_inner + __idx )
 ;

	int  _gen_long_for_opt_loop_already_idx_0 = 	(  g >= load0 )
 ;

	double   local_particle_head  [6];
{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

((local_particle_head)[stmpg1] = ((	(  cid < load0 )
)?((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
]):((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  g_inner * 6 )
 )
])));
}
}	double  xx1 = (local_particle_head)[0] ;

	double  xy1 = (local_particle_head)[1] ;

	double  xz1 = (local_particle_head)[2] ;

	double  vx0 = (local_particle_head)[3] ;

	double  vy0 = (local_particle_head)[4] ;

	double  vz0 = (local_particle_head)[5] ;

(xx1 = 	(  xx1 + -5.00000000000000000e-01 )
);
(xy1 = 	(  xy1 + -5.00000000000000000e-01 )
);
(xz1 = 	(  xz1 + -5.00000000000000000e-01 )
);
	double  rx = 	(  xx1 - Midx )
 ;

	double  ry = 	(  xy1 - Midy )
 ;

	double  rz = 	(  xz1 - Midz )
 ;

	double  xx0 = 	(  xx1 - 	(  Deltat * vx0 )
 )
 ;

	double  xy0 = 	(  xy1 - 	(  Deltat * vy0 )
 )
 ;

	double  xz0 = 	(  xz1 - 	(  Deltat * vz0 )
 )
 ;

	double  Midx0 = 	floor ( xx0 )
 ;

	double  Midx1 = 	floor ( xx1 )
 ;

	double  Midy0 = 	floor ( xy0 )
 ;

	double  Midy1 = 	floor ( xy1 )
 ;

	double  Midz0 = 	floor ( xz0 )
 ;

	double  Midz1 = 	floor ( xz1 )
 ;

	double  rx0 = 	(  xx0 - Midx0 )
 ;

	double  rx1 = 	(  xx1 - Midx1 )
 ;

	double  ry0 = 	(  xy0 - Midy0 )
 ;

	double  ry1 = 	(  xy1 - Midy1 )
 ;

	double  rz0 = 	(  xz0 - Midz0 )
 ;

	double  rz1 = 	(  xz1 - Midz1 )
 ;

	double  dixx0 = 	(  Midx0 - Midx )
 ;

	double  dixx1 = 	(  Midx1 - Midx )
 ;

	double  dixy0 = 	(  Midy0 - Midy )
 ;

	double  dixy1 = 	(  Midy1 - Midy )
 ;

	double  dixz0 = 	(  Midz0 - Midz )
 ;

	double  dixz1 = 	(  Midz1 - Midz )
 ;

	double   f0_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x0)[i] = 0);
}
}((f0_x0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[0] = 	(  	(  (f0_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 )
);
((f0_x0)[1] = 	(  	(  (f0_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x0)[2] = 	(  	(  (f0_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[3] = 	(  	(  (f0_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[4] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  (f0_x0)[4] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x0)[i] = 0);
}
}((f1_x0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
);
((f1_x0)[0] = 	(  	(  (f1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
);
((f1_x0)[1] = 	(  	(  (f1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  5.00000000000000000e-01 * rx0 )
);
((f1_x0)[2] = 	(  	(  (f1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  (f1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   if1_x0  [5];
((if1_x0)[0] = 1);
((if1_x0)[1] = 1);
((if1_x0)[3] = 0);
((if1_x0)[4] = 0);
((if1_x0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x0)[0] = 	(  	(  (if1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x0)[1] = 	(  	(  (if1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x0)[2] = 	(  	(  (if1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  (if1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f0_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y0)[i] = 0);
}
}((f0_y0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[0] = 	(  	(  (f0_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 )
);
((f0_y0)[1] = 	(  	(  (f0_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y0)[2] = 	(  	(  (f0_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[3] = 	(  	(  (f0_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[4] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  (f0_y0)[4] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y0)[i] = 0);
}
}((f1_y0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
);
((f1_y0)[0] = 	(  	(  (f1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
);
((f1_y0)[1] = 	(  	(  (f1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  5.00000000000000000e-01 * ry0 )
);
((f1_y0)[2] = 	(  	(  (f1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  (f1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   if1_y0  [5];
((if1_y0)[0] = 1);
((if1_y0)[1] = 1);
((if1_y0)[3] = 0);
((if1_y0)[4] = 0);
((if1_y0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y0)[0] = 	(  	(  (if1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y0)[1] = 	(  	(  (if1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y0)[2] = 	(  	(  (if1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  (if1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f0_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z0)[i] = 0);
}
}((f0_z0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[0] = 	(  	(  (f0_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 )
);
((f0_z0)[1] = 	(  	(  (f0_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z0)[2] = 	(  	(  (f0_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[3] = 	(  	(  (f0_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[4] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  (f0_z0)[4] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z0)[i] = 0);
}
}((f1_z0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
);
((f1_z0)[0] = 	(  	(  (f1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
);
((f1_z0)[1] = 	(  	(  (f1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  5.00000000000000000e-01 * rz0 )
);
((f1_z0)[2] = 	(  	(  (f1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  (f1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   if1_z0  [5];
((if1_z0)[0] = 1);
((if1_z0)[1] = 1);
((if1_z0)[3] = 0);
((if1_z0)[4] = 0);
((if1_z0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z0)[0] = 	(  	(  (if1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z0)[1] = 	(  	(  (if1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z0)[2] = 	(  	(  (if1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  (if1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f0_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x1)[i] = 0);
}
}((f0_x1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[0] = 	(  	(  (f0_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 )
);
((f0_x1)[1] = 	(  	(  (f0_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x1)[2] = 	(  	(  (f0_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[3] = 	(  	(  (f0_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[4] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  (f0_x1)[4] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x1)[i] = 0);
}
}((f1_x1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((f1_x1)[0] = 	(  	(  (f1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((f1_x1)[1] = 	(  	(  (f1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  5.00000000000000000e-01 * rx1 )
);
((f1_x1)[2] = 	(  	(  (f1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  (f1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   if1_x1  [5];
((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_x1)[3] = 0);
((if1_x1)[4] = 0);
((if1_x1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x1)[0] = 	(  	(  (if1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x1)[1] = 	(  	(  (if1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x1)[2] = 	(  	(  (if1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  (if1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f0_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y1)[i] = 0);
}
}((f0_y1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[0] = 	(  	(  (f0_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 )
);
((f0_y1)[1] = 	(  	(  (f0_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y1)[2] = 	(  	(  (f0_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[3] = 	(  	(  (f0_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[4] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  (f0_y1)[4] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y1)[i] = 0);
}
}((f1_y1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((f1_y1)[0] = 	(  	(  (f1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((f1_y1)[1] = 	(  	(  (f1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  5.00000000000000000e-01 * ry1 )
);
((f1_y1)[2] = 	(  	(  (f1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  (f1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   if1_y1  [5];
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_y1)[3] = 0);
((if1_y1)[4] = 0);
((if1_y1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y1)[0] = 	(  	(  (if1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y1)[1] = 	(  	(  (if1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y1)[2] = 	(  	(  (if1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  (if1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f0_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z1)[i] = 0);
}
}((f0_z1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[0] = 	(  	(  (f0_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 )
);
((f0_z1)[1] = 	(  	(  (f0_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z1)[2] = 	(  	(  (f0_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[3] = 	(  	(  (f0_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[4] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  (f0_z1)[4] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   f1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z1)[i] = 0);
}
}((f1_z1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((f1_z1)[0] = 	(  	(  (f1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((f1_z1)[1] = 	(  	(  (f1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  5.00000000000000000e-01 * rz1 )
);
((f1_z1)[2] = 	(  	(  (f1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  (f1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   if1_z1  [5];
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((if1_z1)[3] = 0);
((if1_z1)[4] = 0);
((if1_z1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z1)[0] = 	(  	(  (if1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z1)[1] = 	(  	(  (if1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z1)[2] = 	(  	(  (if1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  (if1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double  AllEx = 0 ;

	double  AllEy = 0 ;

	double  AllEz = 0 ;

{
	long  idz ;

	for ((idz = 0) ; 	(  idz < 5 )
 ; (idz = 	(  idz + 1 )
))
	{
{
	long  idy ;

	for ((idy = 0) ; 	(  idy < 5 )
 ; (idy = 	(  idy + 1 )
))
	{
{
	long  idx ;

	for ((idx = 0) ; 	(  idx < 4 )
 ; (idx = 	(  idx + 1 )
))
	{
(AllEx = 	(  AllEx + 	(  	(  (shE0)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_x1)[idx] * 	(  (f0_y1)[idy] * (f0_z1)[idz] )
 )
 )
 )
);
(AllEy = 	(  AllEy + 	(  	(  (shE0)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_y1)[idx] * 	(  (f0_z1)[idy] * (f0_x1)[idz] )
 )
 )
 )
);
(AllEz = 	(  AllEz + 	(  	(  (shE0)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_z1)[idx] * 	(  (f0_x1)[idy] * (f0_y1)[idz] )
 )
 )
 )
);
}
}}
}}
}	double  allincfvx ;

	double  allincfvy ;

	double  allincfvz ;

(allincfvx = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEx )
 )
);
(allincfvy = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEy )
 )
);
(allincfvz = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEz )
 )
);
	double  DT = Deltat ;

{
	double  x0 ;

(x0 = 	(  xx0 + XO )
);
	double  y0 = 	(  xy0 + YO )
 ;

	double  z0 = 	(  	(  xz0 + ZO )
 - zmid )
 ;

	double  x1 = 	(  xx1 + XO )
 ;

	double  y1 = 	(  xy1 + YO )
 ;

	double  z1 = 	(  	(  xz1 + ZO )
 - zmid )
 ;

	double  mzero = 0.00000000000000000e+00 ;

	double  iBx = 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z0)[xyzz] * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 + mzero )
 ;

	double  x2 = 	(  	(  	(  -1.00000000000000000e+00 * x0 )
 + 	(  2.00000000000000000e+00 * x1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvx + 	(  -1.00000000000000000e+00 * iBx )
 )
 )
 )
 )
 )
 ;

	double  rx2 = 	(  	(  x2 - XO )
 - 	floor ( 	(  x2 - XO )
 )
 )
 ;

	double  dixx2 = 	(  	floor ( 	(  x2 - XO )
 )
 - Midx )
 ;

	double   f0_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x2)[i] = 0);
}
}((f0_x2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[0] = 	(  	(  (f0_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 )
);
((f0_x2)[1] = 	(  	(  (f0_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x2)[2] = 	(  	(  (f0_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[3] = 	(  	(  (f0_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[4] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  (f0_x2)[4] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   f1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x2)[i] = 0);
}
}((f1_x2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
((f1_x2)[0] = 	(  	(  (f1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
);
((f1_x2)[1] = 	(  	(  (f1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  5.00000000000000000e-01 * rx2 )
);
((f1_x2)[2] = 	(  	(  (f1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  (f1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   if1_x2  [5];
((if1_x2)[0] = 1);
((if1_x2)[1] = 1);
((if1_x2)[3] = 0);
((if1_x2)[4] = 0);
((if1_x2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x2)[0] = 	(  	(  (if1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x2)[1] = 	(  	(  (if1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x2)[2] = 	(  	(  (if1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  (if1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double  iBy = 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  0.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x1)[xyzx] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z1)[xyzz] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 ;

	double  y2 = 	(  	(  	(  -1.00000000000000000e+00 * y0 )
 + 	(  2.00000000000000000e+00 * y1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvy + 	(  -1.00000000000000000e+00 * iBy )
 )
 )
 )
 )
 )
 ;

	double  ry2 = 	(  	(  y2 - YO )
 - 	floor ( 	(  y2 - YO )
 )
 )
 ;

	double  dixy2 = 	(  	floor ( 	(  y2 - YO )
 )
 - Midy )
 ;

	double   f0_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y2)[i] = 0);
}
}((f0_y2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[0] = 	(  	(  (f0_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 )
);
((f0_y2)[1] = 	(  	(  (f0_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y2)[2] = 	(  	(  (f0_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[3] = 	(  	(  (f0_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[4] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  (f0_y2)[4] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   f1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y2)[i] = 0);
}
}((f1_y2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
((f1_y2)[0] = 	(  	(  (f1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
);
((f1_y2)[1] = 	(  	(  (f1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  5.00000000000000000e-01 * ry2 )
);
((f1_y2)[2] = 	(  	(  (f1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  (f1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   if1_y2  [5];
((if1_y2)[0] = 1);
((if1_y2)[1] = 1);
((if1_y2)[3] = 0);
((if1_y2)[4] = 0);
((if1_y2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y2)[0] = 	(  	(  (if1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y2)[1] = 	(  	(  (if1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y2)[2] = 	(  	(  (if1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  (if1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double  iBz = 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x2)[xyzx] * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 ;

	double  z2 = 	(  	(  	(  -1.00000000000000000e+00 * z0 )
 + 	(  2.00000000000000000e+00 * z1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvz + 	(  -1.00000000000000000e+00 * iBz )
 )
 )
 )
 )
 )
 ;

	double  rz2 = 	(  	(  z2 - 	(  ZO - zmid )
 )
 - 	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 )
 ;

	double  dixz2 = 	(  	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 - Midz )
 ;

	double   f0_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z2)[i] = 0);
}
}((f0_z2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[0] = 	(  	(  (f0_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 )
);
((f0_z2)[1] = 	(  	(  (f0_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z2)[2] = 	(  	(  (f0_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[3] = 	(  	(  (f0_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[4] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  (f0_z2)[4] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   f1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z2)[i] = 0);
}
}((f1_z2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
((f1_z2)[0] = 	(  	(  (f1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
);
((f1_z2)[1] = 	(  	(  (f1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  5.00000000000000000e-01 * rz2 )
);
((f1_z2)[2] = 	(  	(  (f1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  (f1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   if1_z2  [5];
((if1_z2)[0] = 1);
((if1_z2)[1] = 1);
((if1_z2)[3] = 0);
((if1_z2)[4] = 0);
((if1_z2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z2)[0] = 	(  	(  (if1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z2)[1] = 	(  	(  (if1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z2)[2] = 	(  	(  (if1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  (if1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_x1)[xyzx] - (if1_x0)[xyzx] )
 * 	(  (f0_y0)[xyzy] * (f0_z0)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * 	(  (f0_x1)[xyzx] * (f0_z0)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * 	(  (f0_x1)[xyzx] * (f0_y1)[xyzy] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * 	(  (f0_y1)[xyzy] * (f0_z1)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * 	(  (f0_x2)[xyzx] * (f0_z1)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_z2)[xyzz] - (if1_z1)[xyzz] )
 * 	(  (f0_x2)[xyzx] * (f0_y2)[xyzy] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}	double  newvx = 	(  	(  x2 - x1 )
 / DT )
 ;

	double  newvy = 	(  	(  y2 - y1 )
 / DT )
 ;

	double  newvz = 	(  	(  z2 - z1 )
 / DT )
 ;

	double  newxx = 	(  x2 - XO )
 ;

	double  newxy = 	(  y2 - YO )
 ;

	double  newxz = 	(  	(  z2 + zmid )
 - ZO )
 ;

(newxx = 	(  newxx + 5.00000000000000000e-01 )
);
(newxy = 	(  newxy + 5.00000000000000000e-01 )
);
(newxz = 	(  newxz + 5.00000000000000000e-01 )
);
}{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

	if (  	(  cid < load0 )
  ){  
		((	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
] = (local_particle_head)[stmpg1]);

	}else{
		0;

	 }

}
}}
0;
}	__syncthreads (  )
;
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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  lgGG817621_1 = 0 ;

	for (0 ; 	(  lgGG817621_1 < 	(  3 * 5 )
 )
 ; (lgGG817621_1 = 	(  lgGG817621_1 + __xlen )
))
	{
	int  ridx = 	(  lgGG817621_1 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  FoutJ + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx] = (	(  shJ0 + total_idx )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;

	}else{
		0;

	 }

}
}{
	long  allgid ;

	for ((allgid = 0) ; 	(  allgid < numgrid )
 ; (allgid = 	(  allgid + 1 )
))
	{
	int  new_load_tmp = (xyzw)[	(  4 * 	(  	(  __idy * numgrid )
 + allgid )
 )
] ;

	long  c_gid = allgid ;

(cr_allgid = allgid);
(use_local_particle_position = 0);
(mdx = 	(  c_gid % XLEN )
);
(mdy = 	(  	(  c_gid / XLEN )
 % YLEN )
);
(mdz = 	(  c_gid / 	(  XLEN * YLEN )
 )
);
	int  load0 = new_load_tmp ;

	int  new_load = new_load_tmp ;

	const long  global_idy_tmp = __idy ;

	if (  load0  ){  
			double  TX0 = Tori_X0 ;

	long  i_idy = __idy ;

	double  XO = (xoffset)[i_idy] ;

	double  YO = (yoffset)[i_idy] ;

	double  ZO = (zoffset)[i_idy] ;

	double  Midx = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[0] )
):(mdx)) ;

	double  Midy = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[1] )
):(mdy)) ;

	double  Midz = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[2] )
):(mdz)) ;

	if (  	(  Midx < 0 )
  ){  
		(Midx = 0);

	}else{
		0;

	 }

	if (  	(  Midy < 0 )
  ){  
		(Midy = 0);

	}else{
		0;

	 }

	if (  	(  Midz < 0 )
  ){  
		(Midz = 0);

	}else{
		0;

	 }

	if (  	(  Midx > 	(  XLEN - 1 )
 )
  ){  
		(Midx = 	(  XLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midy > 	(  YLEN - 1 )
 )
  ){  
		(Midy = 	(  YLEN - 1 )
);

	}else{
		0;

	 }

	if (  	(  Midz > 	(  ZLEN - 1 )
 )
  ){  
		(Midz = 	(  ZLEN - 1 )
);

	}else{
		0;

	 }

	int  iMidx = Midx ;

	int  iMidy = Midy ;

	int  iMidz = Midz ;

	int  Bidx = 	(  Midx - 1 )
 ;

	int  Bidy = 	(  Midy - 1 )
 ;

	int  Bidz = 	(  Midz - 1 )
 ;

	int  bBidx = 	(  Midx - 2 )
 ;

	int  bBidy = 	(  Midy - 2 )
 ;

	int  bBidz = 	(  Midz - 2 )
 ;

	double  QE_MASS = 	(  Charge0 / Mass0 )
 ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  MYGEN1286 = 0 ;

	for (0 ; 	(  MYGEN1286 < 	(  3 * 5 )
 )
 ; (MYGEN1286 = 	(  MYGEN1286 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1286 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE1 + total_idx )
)[ridx] = (	(  fieldE1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1288 = 0 ;

	for (0 ; 	(  MYGEN1288 < 	(  3 * 5 )
 )
 ; (MYGEN1288 = 	(  MYGEN1288 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1288 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shE0 + total_idx )
)[ridx] = (	(  fieldE + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1290 = 0 ;

	for (0 ; 	(  MYGEN1290 < 	(  3 * 5 )
 )
 ; (MYGEN1290 = 	(  MYGEN1290 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1290 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB0 + total_idx )
)[ridx] = (	(  fieldB + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1292 = 0 ;

	for (0 ; 	(  MYGEN1292 < 	(  3 * 5 )
 )
 ; (MYGEN1292 = 	(  MYGEN1292 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1292 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shB1 + total_idx )
)[ridx] = (	(  fieldB1 + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}{
	long  MYGEN1294 = 0 ;

	for (0 ; 	(  MYGEN1294 < 	(  3 * 5 )
 )
 ; (MYGEN1294 = 	(  MYGEN1294 + __xlen )
))
	{
	int  ridx = 	(  MYGEN1294 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  shJ0 + total_idx )
)[ridx] = (	(  FoutJ + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;
{
	int  g_inner ;

	for ((g_inner = 0) ; 	(  g_inner < load0 )
 ; (g_inner = 	(  g_inner + __xlen )
))
	{
	double  simd_mask = 1 ;

	int  g = 	(  g_inner + __idx )
 ;

	int  _gen_long_for_opt_loop_already_idx_0 = 	(  g >= load0 )
 ;

	double   local_particle_head  [6];
{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

((local_particle_head)[stmpg1] = ((	(  cid < load0 )
)?((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
]):((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  g_inner * 6 )
 )
])));
}
}	double  xx1 = (local_particle_head)[0] ;

	double  xy1 = (local_particle_head)[1] ;

	double  xz1 = (local_particle_head)[2] ;

	double  vx0 = (local_particle_head)[3] ;

	double  vy0 = (local_particle_head)[4] ;

	double  vz0 = (local_particle_head)[5] ;

(xx1 = 	(  xx1 + -5.00000000000000000e-01 )
);
(xy1 = 	(  xy1 + -5.00000000000000000e-01 )
);
(xz1 = 	(  xz1 + -5.00000000000000000e-01 )
);
	double  rx = 	(  xx1 - Midx )
 ;

	double  ry = 	(  xy1 - Midy )
 ;

	double  rz = 	(  xz1 - Midz )
 ;

	double  xx0 = 	(  xx1 - 	(  Deltat * vx0 )
 )
 ;

	double  xy0 = 	(  xy1 - 	(  Deltat * vy0 )
 )
 ;

	double  xz0 = 	(  xz1 - 	(  Deltat * vz0 )
 )
 ;

	double  Midx0 = 	floor ( xx0 )
 ;

	double  Midx1 = 	floor ( xx1 )
 ;

	double  Midy0 = 	floor ( xy0 )
 ;

	double  Midy1 = 	floor ( xy1 )
 ;

	double  Midz0 = 	floor ( xz0 )
 ;

	double  Midz1 = 	floor ( xz1 )
 ;

	double  rx0 = 	(  xx0 - Midx0 )
 ;

	double  rx1 = 	(  xx1 - Midx1 )
 ;

	double  ry0 = 	(  xy0 - Midy0 )
 ;

	double  ry1 = 	(  xy1 - Midy1 )
 ;

	double  rz0 = 	(  xz0 - Midz0 )
 ;

	double  rz1 = 	(  xz1 - Midz1 )
 ;

	double  dixx0 = 	(  Midx0 - Midx )
 ;

	double  dixx1 = 	(  Midx1 - Midx )
 ;

	double  dixy0 = 	(  Midy0 - Midy )
 ;

	double  dixy1 = 	(  Midy1 - Midy )
 ;

	double  dixz0 = 	(  Midz0 - Midz )
 ;

	double  dixz1 = 	(  Midz1 - Midz )
 ;

	double   f0_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x0)[i] = 0);
}
}((f0_x0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[0] = 	(  	(  (f0_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 )
);
((f0_x0)[1] = 	(  	(  (f0_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x0)[2] = 	(  	(  (f0_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[3] = 	(  	(  (f0_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x0)[4] * 	- ( dixx0 )
 )
 )
);
((f0_x0)[4] = 	(  (f0_x0)[4] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x0)[i] = 0);
}
}((f1_x0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
);
((f1_x0)[0] = 	(  	(  (f1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
);
((f1_x0)[1] = 	(  	(  (f1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  5.00000000000000000e-01 * rx0 )
);
((f1_x0)[2] = 	(  	(  (f1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((f1_x0)[3] = 	(  (f1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   if1_x0  [5];
((if1_x0)[0] = 1);
((if1_x0)[1] = 1);
((if1_x0)[3] = 0);
((if1_x0)[4] = 0);
((if1_x0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x0)[0] = 	(  	(  (if1_x0)[0] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[1] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x0)[1] = 	(  	(  (if1_x0)[1] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[2] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x0)[2] = 	(  	(  (if1_x0)[2] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x0)[3] * 	- ( dixx0 )
 )
 )
);
((if1_x0)[3] = 	(  (if1_x0)[3] * 	(  dixx0 + 1.00000000000000000e+00 )
 )
);
	double   f0_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y0)[i] = 0);
}
}((f0_y0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[0] = 	(  	(  (f0_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 )
);
((f0_y0)[1] = 	(  	(  (f0_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y0)[2] = 	(  	(  (f0_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[3] = 	(  	(  (f0_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y0)[4] * 	- ( dixy0 )
 )
 )
);
((f0_y0)[4] = 	(  (f0_y0)[4] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y0)[i] = 0);
}
}((f1_y0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
);
((f1_y0)[0] = 	(  	(  (f1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
);
((f1_y0)[1] = 	(  	(  (f1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  5.00000000000000000e-01 * ry0 )
);
((f1_y0)[2] = 	(  	(  (f1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((f1_y0)[3] = 	(  (f1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   if1_y0  [5];
((if1_y0)[0] = 1);
((if1_y0)[1] = 1);
((if1_y0)[3] = 0);
((if1_y0)[4] = 0);
((if1_y0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y0)[0] = 	(  	(  (if1_y0)[0] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[1] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y0)[1] = 	(  	(  (if1_y0)[1] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[2] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y0)[2] = 	(  	(  (if1_y0)[2] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y0)[3] * 	- ( dixy0 )
 )
 )
);
((if1_y0)[3] = 	(  (if1_y0)[3] * 	(  dixy0 + 1.00000000000000000e+00 )
 )
);
	double   f0_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z0)[i] = 0);
}
}((f0_z0)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[0] = 	(  	(  (f0_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 )
);
((f0_z0)[1] = 	(  	(  (f0_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z0)[2] = 	(  	(  (f0_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[3] = 	(  	(  (f0_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z0)[4] * 	- ( dixz0 )
 )
 )
);
((f0_z0)[4] = 	(  (f0_z0)[4] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z0)[i] = 0);
}
}((f1_z0)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
);
((f1_z0)[0] = 	(  	(  (f1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
);
((f1_z0)[1] = 	(  	(  (f1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  5.00000000000000000e-01 * rz0 )
);
((f1_z0)[2] = 	(  	(  (f1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((f1_z0)[3] = 	(  (f1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   if1_z0  [5];
((if1_z0)[0] = 1);
((if1_z0)[1] = 1);
((if1_z0)[3] = 0);
((if1_z0)[4] = 0);
((if1_z0)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z0)[0] = 	(  	(  (if1_z0)[0] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[1] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z0)[1] = 	(  	(  (if1_z0)[1] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[2] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z0)[2] = 	(  	(  (if1_z0)[2] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z0)[3] * 	- ( dixz0 )
 )
 )
);
((if1_z0)[3] = 	(  (if1_z0)[3] * 	(  dixz0 + 1.00000000000000000e+00 )
 )
);
	double   f0_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x1)[i] = 0);
}
}((f0_x1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[0] = 	(  	(  (f0_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 )
);
((f0_x1)[1] = 	(  	(  (f0_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x1)[2] = 	(  	(  (f0_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[3] = 	(  	(  (f0_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x1)[4] * 	- ( dixx1 )
 )
 )
);
((f0_x1)[4] = 	(  (f0_x1)[4] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x1)[i] = 0);
}
}((f1_x1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((f1_x1)[0] = 	(  	(  (f1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((f1_x1)[1] = 	(  	(  (f1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  5.00000000000000000e-01 * rx1 )
);
((f1_x1)[2] = 	(  	(  (f1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((f1_x1)[3] = 	(  (f1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   if1_x1  [5];
((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_x1)[3] = 0);
((if1_x1)[4] = 0);
((if1_x1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x1)[0] = 	(  	(  (if1_x1)[0] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[1] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x1)[1] = 	(  	(  (if1_x1)[1] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[2] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x1)[2] = 	(  	(  (if1_x1)[2] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x1)[3] * 	- ( dixx1 )
 )
 )
);
((if1_x1)[3] = 	(  (if1_x1)[3] * 	(  dixx1 + 1.00000000000000000e+00 )
 )
);
	double   f0_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y1)[i] = 0);
}
}((f0_y1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[0] = 	(  	(  (f0_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 )
);
((f0_y1)[1] = 	(  	(  (f0_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y1)[2] = 	(  	(  (f0_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[3] = 	(  	(  (f0_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y1)[4] * 	- ( dixy1 )
 )
 )
);
((f0_y1)[4] = 	(  (f0_y1)[4] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y1)[i] = 0);
}
}((f1_y1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((f1_y1)[0] = 	(  	(  (f1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((f1_y1)[1] = 	(  	(  (f1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  5.00000000000000000e-01 * ry1 )
);
((f1_y1)[2] = 	(  	(  (f1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((f1_y1)[3] = 	(  (f1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   if1_y1  [5];
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_y1)[3] = 0);
((if1_y1)[4] = 0);
((if1_y1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y1)[0] = 	(  	(  (if1_y1)[0] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[1] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y1)[1] = 	(  	(  (if1_y1)[1] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[2] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y1)[2] = 	(  	(  (if1_y1)[2] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y1)[3] * 	- ( dixy1 )
 )
 )
);
((if1_y1)[3] = 	(  (if1_y1)[3] * 	(  dixy1 + 1.00000000000000000e+00 )
 )
);
	double   f0_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z1)[i] = 0);
}
}((f0_z1)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[0] = 	(  	(  (f0_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 )
);
((f0_z1)[1] = 	(  	(  (f0_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z1)[2] = 	(  	(  (f0_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[3] = 	(  	(  (f0_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z1)[4] * 	- ( dixz1 )
 )
 )
);
((f0_z1)[4] = 	(  (f0_z1)[4] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   f1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z1)[i] = 0);
}
}((f1_z1)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((f1_z1)[0] = 	(  	(  (f1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((f1_z1)[1] = 	(  	(  (f1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  5.00000000000000000e-01 * rz1 )
);
((f1_z1)[2] = 	(  	(  (f1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((f1_z1)[3] = 	(  (f1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double   if1_z1  [5];
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((if1_z1)[3] = 0);
((if1_z1)[4] = 0);
((if1_z1)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z1)[0] = 	(  	(  (if1_z1)[0] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[1] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z1)[1] = 	(  	(  (if1_z1)[1] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[2] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z1)[2] = 	(  	(  (if1_z1)[2] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z1)[3] * 	- ( dixz1 )
 )
 )
);
((if1_z1)[3] = 	(  (if1_z1)[3] * 	(  dixz1 + 1.00000000000000000e+00 )
 )
);
	double  AllEx = 0 ;

	double  AllEy = 0 ;

	double  AllEz = 0 ;

{
	long  idz ;

	for ((idz = 0) ; 	(  idz < 5 )
 ; (idz = 	(  idz + 1 )
))
	{
{
	long  idy ;

	for ((idy = 0) ; 	(  idy < 5 )
 ; (idy = 	(  idy + 1 )
))
	{
{
	long  idx ;

	for ((idx = 0) ; 	(  idx < 4 )
 ; (idx = 	(  idx + 1 )
))
	{
(AllEx = 	(  AllEx + 	(  	(  (shE0)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  0 + 	(  3 * 	(  idx + 	(  5 * 	(  idy + 	(  idz * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_x1)[idx] * 	(  (f0_y1)[idy] * (f0_z1)[idz] )
 )
 )
 )
);
(AllEy = 	(  AllEy + 	(  	(  (shE0)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  1 + 	(  3 * 	(  idz + 	(  5 * 	(  idx + 	(  idy * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_y1)[idx] * 	(  (f0_z1)[idy] * (f0_x1)[idz] )
 )
 )
 )
);
(AllEz = 	(  AllEz + 	(  	(  (shE0)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] + (shE1)[	(  2 + 	(  3 * 	(  idy + 	(  5 * 	(  idz + 	(  idx * 5 )
 )
 )
 )
 )
 )
] )
 * 	(  (f1_z1)[idx] * 	(  (f0_x1)[idy] * (f0_y1)[idz] )
 )
 )
 )
);
}
}}
}}
}	double  allincfvx ;

	double  allincfvy ;

	double  allincfvz ;

(allincfvx = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEx )
 )
);
(allincfvy = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEy )
 )
);
(allincfvz = 	(  5.00000000000000000e-01 * 	(  Deltat * AllEz )
 )
);
	double  DT = Deltat ;

{
	double  x0 ;

(x0 = 	(  xx0 + XO )
);
	double  y0 = 	(  xy0 + YO )
 ;

	double  z0 = 	(  	(  xz0 + ZO )
 - zmid )
 ;

	double  x1 = 	(  xx1 + XO )
 ;

	double  y1 = 	(  xy1 + YO )
 ;

	double  z1 = 	(  	(  xz1 + ZO )
 - zmid )
 ;

	double  mzero = 0.00000000000000000e+00 ;

	double  iBx = 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z0)[xyzz] * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 + mzero )
 ;

	double  x2 = 	(  	(  	(  -1.00000000000000000e+00 * x0 )
 + 	(  2.00000000000000000e+00 * x1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvx + 	(  -1.00000000000000000e+00 * iBx )
 )
 )
 )
 )
 )
 ;

	double  rx2 = 	(  	(  x2 - XO )
 - 	floor ( 	(  x2 - XO )
 )
 )
 ;

	double  dixx2 = 	(  	floor ( 	(  x2 - XO )
 )
 - Midx )
 ;

	double   f0_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x2)[i] = 0);
}
}((f0_x2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[0] = 	(  	(  (f0_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 )
);
((f0_x2)[1] = 	(  	(  (f0_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_x2)[2] = 	(  	(  (f0_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x2)[3] = 	(  	(  (f0_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_x2)[4] * 	- ( dixx2 )
 )
 )
);
((f0_x2)[4] = 	(  (f0_x2)[4] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   f1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x2)[i] = 0);
}
}((f1_x2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
((f1_x2)[0] = 	(  	(  (f1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
);
((f1_x2)[1] = 	(  	(  (f1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  5.00000000000000000e-01 * rx2 )
);
((f1_x2)[2] = 	(  	(  (f1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((f1_x2)[3] = 	(  (f1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double   if1_x2  [5];
((if1_x2)[0] = 1);
((if1_x2)[1] = 1);
((if1_x2)[3] = 0);
((if1_x2)[4] = 0);
((if1_x2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_x2)[0] = 	(  	(  (if1_x2)[0] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[1] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_x2)[1] = 	(  	(  (if1_x2)[1] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[2] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_x2)[2] = 	(  	(  (if1_x2)[2] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_x2)[3] * 	- ( dixx2 )
 )
 )
);
((if1_x2)[3] = 	(  (if1_x2)[3] * 	(  dixx2 + 1.00000000000000000e+00 )
 )
);
	double  iBy = 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  0.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB0)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x1)[xyzx] * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z1)[xyzz] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 ;

	double  y2 = 	(  	(  	(  -1.00000000000000000e+00 * y0 )
 + 	(  2.00000000000000000e+00 * y1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvy + 	(  -1.00000000000000000e+00 * iBy )
 )
 )
 )
 )
 )
 ;

	double  ry2 = 	(  	(  y2 - YO )
 - 	floor ( 	(  y2 - YO )
 )
 )
 ;

	double  dixy2 = 	(  	floor ( 	(  y2 - YO )
 )
 - Midy )
 ;

	double   f0_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y2)[i] = 0);
}
}((f0_y2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[0] = 	(  	(  (f0_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 )
);
((f0_y2)[1] = 	(  	(  (f0_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_y2)[2] = 	(  	(  (f0_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y2)[3] = 	(  	(  (f0_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_y2)[4] * 	- ( dixy2 )
 )
 )
);
((f0_y2)[4] = 	(  (f0_y2)[4] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   f1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y2)[i] = 0);
}
}((f1_y2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
((f1_y2)[0] = 	(  	(  (f1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
);
((f1_y2)[1] = 	(  	(  (f1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  5.00000000000000000e-01 * ry2 )
);
((f1_y2)[2] = 	(  	(  (f1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((f1_y2)[3] = 	(  (f1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double   if1_y2  [5];
((if1_y2)[0] = 1);
((if1_y2)[1] = 1);
((if1_y2)[3] = 0);
((if1_y2)[4] = 0);
((if1_y2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_y2)[0] = 	(  	(  (if1_y2)[0] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[1] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_y2)[1] = 	(  	(  (if1_y2)[1] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[2] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_y2)[2] = 	(  	(  (if1_y2)[2] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_y2)[3] * 	- ( dixy2 )
 )
 )
);
((if1_y2)[3] = 	(  (if1_y2)[3] * 	(  dixy2 + 1.00000000000000000e+00 )
 )
);
	double  iBz = 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * 0.00000000000000000e+00 )
 + 	(  0.00000000000000000e+00 + 	(  	(  	(  -1.00000000000000000e+00 * 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x2)[xyzx] * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 + 	(  0.00000000000000000e+00 + ({
	double  tmpBfd = 0.00000000000000000e+00 ;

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

(tmpBfd = 	(  tmpBfd + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}tmpBfd;
}) )
 )
 * DT )
 )
 )
 )
 )
 ;

	double  z2 = 	(  	(  	(  -1.00000000000000000e+00 * z0 )
 + 	(  2.00000000000000000e+00 * z1 )
 )
 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  QE_MASS * 	(  Deltat * 	(  allincfvz + 	(  -1.00000000000000000e+00 * iBz )
 )
 )
 )
 )
 )
 ;

	double  rz2 = 	(  	(  z2 - 	(  ZO - zmid )
 )
 - 	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 )
 ;

	double  dixz2 = 	(  	floor ( 	(  z2 - 	(  ZO - zmid )
 )
 )
 - Midz )
 ;

	double   f0_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z2)[i] = 0);
}
}((f0_z2)[1] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[0] = 	(  	(  (f0_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[2] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 )
);
((f0_z2)[1] = 	(  	(  (f0_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[3] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f0_z2)[2] = 	(  	(  (f0_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z2)[3] = 	(  	(  (f0_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f0_z2)[4] * 	- ( dixz2 )
 )
 )
);
((f0_z2)[4] = 	(  (f0_z2)[4] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   f1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z2)[i] = 0);
}
}((f1_z2)[1] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
((f1_z2)[0] = 	(  	(  (f1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[2] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
);
((f1_z2)[1] = 	(  	(  (f1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  5.00000000000000000e-01 * rz2 )
);
((f1_z2)[2] = 	(  	(  (f1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (f1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((f1_z2)[3] = 	(  (f1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
	double   if1_z2  [5];
((if1_z2)[0] = 1);
((if1_z2)[1] = 1);
((if1_z2)[3] = 0);
((if1_z2)[4] = 0);
((if1_z2)[1] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((if1_z2)[0] = 	(  	(  (if1_z2)[0] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[1] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[2] = 	(  	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
);
((if1_z2)[1] = 	(  	(  (if1_z2)[1] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[2] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((if1_z2)[2] = 	(  	(  (if1_z2)[2] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
 + 	(  (if1_z2)[3] * 	- ( dixz2 )
 )
 )
);
((if1_z2)[3] = 	(  (if1_z2)[3] * 	(  dixz2 + 1.00000000000000000e+00 )
 )
);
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_x1)[xyzx] - (if1_x0)[xyzx] )
 * 	(  (f0_y0)[xyzy] * (f0_z0)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * 	(  (f0_x1)[xyzx] * (f0_z0)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_z1)[xyzz] - (if1_z0)[xyzz] )
 * 	(  (f0_x1)[xyzx] * (f0_y1)[xyzy] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * 	(  (f0_y1)[xyzy] * (f0_z1)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 0 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 0 )
] + 	(  	(  grid_geo_x * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * 	(  (f0_x2)[xyzx] * (f0_z1)[xyzz] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 1 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 1 )
] + 	(  	(  grid_geo_y * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}{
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

	double  Jtmp ;

(Jtmp = 	(  simd_mask * 	(  	(  (if1_z2)[xyzz] - (if1_z1)[xyzz] )
 * 	(  (f0_x2)[xyzx] * (f0_y2)[xyzy] )
 )
 )
);
	if (  _gen_long_for_opt_loop_already_idx_0  ){  
		(Jtmp = 0);

	}else{
		0;

	 }

{
	if (  	(  	(  IDX_LOCAL_XLEN == 32 )
 || 	(  IDX_LOCAL_XLEN == 64 )
 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 16 )
 )
);

	}else{
		0;

	 }

	if (  	(  IDX_LOCAL_XLEN >= 16 )
  ){  
		(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 8 )
 )
);

	}else{
		0;

	 }

(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 4 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 2 )
 )
);
(Jtmp = 	(  Jtmp + 	__shfl_down_sync ( FULL_MASK , Jtmp , 1 )
 )
);
	if (  	(  IDX_LOCAL_XLEN <= 32 )
  ){  
			if (  	(  __idx == 0 )
  ){  
		((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }


	}else{
			__syncthreads (  )
;
	if (  	(  	(  __idx % 32 )
 == 0 )
  ){  
		((Jtmp_shd)[	(  __idx >> 5 )
] = Jtmp);

	}else{
		0;

	 }

	__syncthreads (  )
;
	if (  	(  __idx == 0 )
  ){  
		(Jtmp = 	(  Jtmp + (Jtmp_shd)[1] )
);
((shJ0)[	(  	(  allidx * 3 )
 + 2 )
] = 	(  (shJ0)[	(  	(  allidx * 3 )
 + 2 )
] + 	(  	(  grid_geo_z * 	(  1 * 	(  5.00000000000000000e-01 * Charge0 )
 )
 )
 * Jtmp )
 )
);

	}else{
		0;

	 }

	__syncthreads (  )
;

	 }

}}
}}
}}
}	double  newvx = 	(  	(  x2 - x1 )
 / DT )
 ;

	double  newvy = 	(  	(  y2 - y1 )
 / DT )
 ;

	double  newvz = 	(  	(  z2 - z1 )
 / DT )
 ;

	double  newxx = 	(  x2 - XO )
 ;

	double  newxy = 	(  y2 - YO )
 ;

	double  newxz = 	(  	(  z2 + zmid )
 - ZO )
 ;

(newxx = 	(  newxx + 5.00000000000000000e-01 )
);
(newxy = 	(  newxy + 5.00000000000000000e-01 )
);
(newxz = 	(  newxz + 5.00000000000000000e-01 )
);
}{
	long  stmpg1 ;

	for ((stmpg1 = 0) ; 	(  stmpg1 < 6 )
 ; (stmpg1 = 	(  stmpg1 + 1 )
))
	{
	int  cid = 	(  g_inner + __idx )
 ;

	if (  	(  cid < load0 )
  ){  
		((	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[	(  stmpg1 + 	(  cid * 6 )
 )
] = (local_particle_head)[stmpg1]);

	}else{
		0;

	 }

}
}}
0;
}	__syncthreads (  )
;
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

	for ((xyzx = 0) ; 	(  xyzx < 1 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
	int  total_idx = 	(  3 * 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
 ;

{
	long  lgGG817621_1 = 0 ;

	for (0 ; 	(  lgGG817621_1 < 	(  3 * 5 )
 )
 ; (lgGG817621_1 = 	(  lgGG817621_1 + __xlen )
))
	{
	int  ridx = 	(  lgGG817621_1 + __idx )
 ;

	if (  	(  ridx < 	(  3 * 5 )
 )
  ){  
		((	(  FoutJ + 	(  	(  num_ele * 	(  __idy * 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  ZLEN + 	(  2 * ovlp )
 )
 )
 )
 )
 )
 + 	(  0 + 	(  num_ele * 	(  	(  bBidx + ovlp )
 + 	(  	(  XLEN + 	(  2 * ovlp )
 )
 * 	(  	(  	(  xyzy + bBidy )
 + ovlp )
 + 	(  	(  YLEN + 	(  2 * ovlp )
 )
 * 	(  	(  xyzz + bBidz )
 + ovlp )
 )
 )
 )
 )
 )
 )
 )
 )
)[ridx] = (	(  shJ0 + total_idx )
)[ridx]);

	}else{
		0;

	 }

}
}}
}}
}}
}	__syncthreads (  )
;

	}else{
		0;

	 }

	if (  	(  load0 != new_load )
  ){  
		((xyzw)[	(  4 * 	(  	(  __idy * numgrid )
 + allgid )
 )
] = new_load);

	}else{
		0;

	 }

}
}}
