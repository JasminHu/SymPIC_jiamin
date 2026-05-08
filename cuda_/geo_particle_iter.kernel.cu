
#include <math.h>
#include <assert.h>
#include <stdio.h>
#define IDX_OPT_MAX 32
__device__ int  cuda_floorx (double  x ){
	int  ax = x ;

	if (  	(  ax > x )
  ){  
		(ax = 	(  ax + -1 )
);

	}else{
		0;

	 }

	return  ax ;
}

#ifdef IDX_LOCAL_XLEN
#undef IDX_LOCAL_XLEN 
#endif
#define IDX_LOCAL_XLEN 4
__global__ void  cuda_geo_rel_1st_fwd (double *  inoutput ,int *  xyzw ,double *  cu_cache ,int *  cu_xyzw ,int *  xoffset ,int *  yoffset ,int *  zoffset ,double *  fieldE ,double *  fieldB ,double *  fieldB1 ,double *  FoutJ ,long  XLEN ,long  YLEN ,long  ZLEN ,int  ovlp ,long  numvec ,int  num_ele ,long  grid_cache_len ,long  cu_cache_length ,double  DELTA_X ,double  DELTA_Y ,double  DELTA_Z ,double  Mass0 ,double  Charge0 ,double  Deltat ,double  Tori_X0 ,double  Solve_Err ){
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

	__shared__ double   shB0  [375];
	__shared__ double   shB1  [375];
	__shared__ double   shE0  [375];
	__shared__ double   shJ0  [375];
	__shared__ double   shJ1  [	(  IDX_LOCAL_XLEN * 375 )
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
			double  DELTAT = Deltat ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

	double  XO = (xoffset)[__idy] ;

	int  Midx = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[0] )
):(mdx)) ;

	int  Midy = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[1] )
):(mdy)) ;

	int  Midz = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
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

	int  Bidx = 	(  Midx - 2 )
 ;

	int  Bidy = 	(  Midy - 2 )
 ;

	int  Bidz = 	(  Midz - 2 )
 ;

	double  Mass = 1.00000000000000000e+00 ;

	double  Charge = 	(  Charge0 / Mass0 )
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
	long  MYGEN216 = 0 ;

	for (0 ; 	(  MYGEN216 < 	(  3 * 5 )
 )
 ; (MYGEN216 = 	(  MYGEN216 + __xlen )
))
	{
	int  ridx = 	(  MYGEN216 + __idx )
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
	long  MYGEN218 = 0 ;

	for (0 ; 	(  MYGEN218 < 	(  3 * 5 )
 )
 ; (MYGEN218 = 	(  MYGEN218 + __xlen )
))
	{
	int  ridx = 	(  MYGEN218 + __idx )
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
	long  MYGEN220 = 0 ;

	for (0 ; 	(  MYGEN220 < 	(  3 * 5 )
 )
 ; (MYGEN220 = 	(  MYGEN220 + __xlen )
))
	{
	int  ridx = 	(  MYGEN220 + __idx )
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
	long  MYGEN222 = 0 ;

	for (0 ; 	(  MYGEN222 < 	(  3 * 5 )
 )
 ; (MYGEN222 = 	(  MYGEN222 + __xlen )
))
	{
	int  ridx = 	(  MYGEN222 + __idx )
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
	long  lg ;

	for ((lg = 0) ; 	(  lg < 375 )
 ; (lg = 	(  lg + 1 )
))
	{
((shJ1)[	(  	(  lg * IDX_LOCAL_XLEN )
 + __idx )
] = 0);
}
}	__syncthreads (  )
;
	__syncthreads (  )
;
{
	long  gMYGEN224 = 0 ;

	for (0 ; 	(  	(  gMYGEN224 + 	(  __idx * 1 )
 )
 < load0 )
 ; (gMYGEN224 = 	(  gMYGEN224 + 	(  1 * __xlen )
 )
))
	{
	long  iba_tmp = 	(  	(  __idx * 1 )
 + gMYGEN224 )
 ;

	long  numcp = 1 ;

	double   local_particle_head  [	(  1 * 6 )
];
{
{
	long  inner_step ;

	for ((inner_step = 0) ; 	(  inner_step < numcp )
 ; (inner_step = 	(  inner_step + 1 )
))
	{
{
	long  inner_g ;

	for ((inner_g = 0) ; 	(  inner_g < 6 )
 ; (inner_g = 	(  inner_g + 1 )
))
	{
((	(  local_particle_head + 	(  0 * 6 )
 )
)[	(  	(  inner_step * 6 )
 + inner_g )
] = (	(  	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
 + 	(  iba_tmp * 6 )
 )
)[	(  	(  inner_step * 6 )
 + inner_g )
]);
}
}}
}}	double   a_f  [	(  1 * 3 )
];
0;
{
	long  g ;

	for ((g = 0) ; 	(  g < numcp )
 ; (g = 	(  g + 1 )
))
	{
	double  vx0 = (	(  local_particle_head + 	(  g * 6 )
 )
)[3] ;

	double  vy0 = (	(  local_particle_head + 	(  g * 6 )
 )
)[4] ;

	double  vz0 = (	(  local_particle_head + 	(  g * 6 )
 )
)[5] ;

	double  xx1 = 	(  (	(  local_particle_head + 	(  g * 6 )
 )
)[0] - 5.00000000000000000e-01 )
 ;

	double  xy1 = 	(  (	(  local_particle_head + 	(  g * 6 )
 )
)[1] - 5.00000000000000000e-01 )
 ;

	double  xz1 = 	(  (	(  local_particle_head + 	(  g * 6 )
 )
)[2] - 5.00000000000000000e-01 )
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

	double  Midy0 = 	floor ( xy0 )
 ;

	double  Midz0 = 	floor ( xz0 )
 ;

	double  Midx1 = 	floor ( xx1 )
 ;

	double  Midy1 = 	floor ( xy1 )
 ;

	double  Midz1 = 	floor ( xz1 )
 ;

	double  rx0 = 	(  xx0 - Midx0 )
 ;

	double  ry0 = 	(  xy0 - Midy0 )
 ;

	double  rz0 = 	(  xz0 - Midz0 )
 ;

	double  rx1 = 	(  xx1 - Midx1 )
 ;

	double  ry1 = 	(  xy1 - Midy1 )
 ;

	double  rz1 = 	(  xz1 - Midz1 )
 ;

	double  X0 = xx0 ;

	double  X1 = xx1 ;

	double  Y0 = xy0 ;

	double  Y1 = xy1 ;

	double  Z0 = xz0 ;

	double  Z1 = xz1 ;

	double   f0_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x0)[i] = 0);
}
}	double   f1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x0)[i] = 0);
}
}	double   if1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_x0)[i] = 0);
}
}	double   f0_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y0)[i] = 0);
}
}	double   f1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y0)[i] = 0);
}
}	double   if1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_y0)[i] = 0);
}
}	double   f0_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z0)[i] = 0);
}
}	double   f1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z0)[i] = 0);
}
}	double   if1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_z0)[i] = 0);
}
}	double   f0_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x1)[i] = 0);
}
}	double   f1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x1)[i] = 0);
}
}	double   if1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_x1)[i] = 0);
}
}	double   f0_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y1)[i] = 0);
}
}	double   f1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y1)[i] = 0);
}
}	double   if1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_y1)[i] = 0);
}
}	double   f0_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z1)[i] = 0);
}
}	double   f1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z1)[i] = 0);
}
}	double   if1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_z1)[i] = 0);
}
}	int  ixx0 = ((	(  xx0 >= Midx )
)?(1):(0)) ;

	int  ixy0 = ((	(  xy0 >= Midy )
)?(1):(0)) ;

	int  ixz0 = ((	(  xz0 >= Midz )
)?(1):(0)) ;

	int  ixx1 = ((	(  xx1 >= Midx )
)?(1):(0)) ;

	int  ixy1 = ((	(  xy1 >= Midy )
)?(1):(0)) ;

	int  ixz1 = ((	(  xz1 >= Midz )
)?(1):(0)) ;

((if1_x0)[0] = 1);
((if1_x0)[1] = 1);
((if1_y0)[0] = 1);
((if1_y0)[1] = 1);
((if1_z0)[0] = 1);
((if1_z0)[1] = 1);
((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((f0_x0)[	(  0 + ixx0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_x0)[	(  0 + ixx0 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
);
((if1_x0)[	(  0 + ixx0 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_x0)[	(  1 + ixx0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_x0)[	(  1 + ixx0 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
);
((if1_x0)[	(  1 + ixx0 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_x0)[	(  2 + ixx0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_x0)[	(  2 + ixx0 )
] = 	(  5.00000000000000000e-01 * rx0 )
);
((if1_x0)[	(  2 + ixx0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[	(  3 + ixx0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[	(  0 + ixy0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_y0)[	(  0 + ixy0 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
);
((if1_y0)[	(  0 + ixy0 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_y0)[	(  1 + ixy0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_y0)[	(  1 + ixy0 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
);
((if1_y0)[	(  1 + ixy0 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_y0)[	(  2 + ixy0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_y0)[	(  2 + ixy0 )
] = 	(  5.00000000000000000e-01 * ry0 )
);
((if1_y0)[	(  2 + ixy0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[	(  3 + ixy0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[	(  0 + ixz0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_z0)[	(  0 + ixz0 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
);
((if1_z0)[	(  0 + ixz0 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_z0)[	(  1 + ixz0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_z0)[	(  1 + ixz0 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
);
((if1_z0)[	(  1 + ixz0 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_z0)[	(  2 + ixz0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_z0)[	(  2 + ixz0 )
] = 	(  5.00000000000000000e-01 * rz0 )
);
((if1_z0)[	(  2 + ixz0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[	(  3 + ixz0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[	(  0 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_x1)[	(  0 + ixx1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((if1_x1)[	(  0 + ixx1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_x1)[	(  1 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_x1)[	(  1 + ixx1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((if1_x1)[	(  1 + ixx1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_x1)[	(  2 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_x1)[	(  2 + ixx1 )
] = 	(  5.00000000000000000e-01 * rx1 )
);
((if1_x1)[	(  2 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[	(  3 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[	(  0 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_y1)[	(  0 + ixy1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((if1_y1)[	(  0 + ixy1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_y1)[	(  1 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_y1)[	(  1 + ixy1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((if1_y1)[	(  1 + ixy1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_y1)[	(  2 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_y1)[	(  2 + ixy1 )
] = 	(  5.00000000000000000e-01 * ry1 )
);
((if1_y1)[	(  2 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[	(  3 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[	(  0 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_z1)[	(  0 + ixz1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((if1_z1)[	(  0 + ixz1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_z1)[	(  1 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_z1)[	(  1 + ixz1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((if1_z1)[	(  1 + ixz1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_z1)[	(  2 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_z1)[	(  2 + ixz1 )
] = 	(  5.00000000000000000e-01 * rz1 )
);
((if1_z1)[	(  2 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[	(  3 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  Ex1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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
 + 0 )
] * 	(  (f1_x1)[xyzx] * 	(  (f0_y1)[xyzy] * (f0_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}(Ex1 = sum0);
}	double  Ey1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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
 + 1 )
] * 	(  (f1_y1)[xyzy] * 	(  (f0_x1)[xyzx] * (f0_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}(Ey1 = sum0);
}	double  Ez1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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
 + 2 )
] * 	(  (f1_z1)[xyzz] * 	(  (f0_x1)[xyzx] * (f0_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}(Ez1 = sum0);
}	double  res_0 ;

	double  res_1 ;

	double  res_2 ;

{
	double  B0y_intzX1Y1Z0Z1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB0)[	(  	(  allidx * 3 )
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
}(B0y_intzX1Y1Z0Z1 = sum0);
}	double  B0z_intyX1Y0Z0Y1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB0)[	(  	(  allidx * 3 )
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
}(B0z_intyX1Y0Z0Y1 = sum0);
}(res_0 = 	(  	(  Charge * Ex1 )
 + 	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * 	(  B0z_intyX1Y0Z0Y1 + 	(  -1.00000000000000000e+00 * B0y_intzX1Y1Z0Z1 )
 )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  -2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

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
 )
);
}{
	double  B0x_intzX1Y1Z0Z1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB0)[	(  	(  allidx * 3 )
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
}(B0x_intzX1Y1Z0Z1 = sum0);
}(res_1 = 	(  	(  Charge * Ey1 )
 + 	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * B0x_intzX1Y1Z0Z1 )
 )
 + 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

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
 )
 )
 )
);
}(res_2 = 	(  	(  Charge * Ez1 )
 + 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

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
 )
);
	double  X2 = 	(  	(  2 * xx1 )
 - xx0 )
 ;

	double  Y2 = 	(  	(  2 * xy1 )
 - xy0 )
 ;

	double  Z2 = 	(  	(  2 * xz1 )
 - xz0 )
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
}	double   f1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x2)[i] = 0);
}
}	double   if1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_x2)[i] = 0);
}
}	double   df0_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_x2)[i] = 0);
}
}	double   dif1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_x2)[i] = 0);
}
}	double   f0_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y2)[i] = 0);
}
}	double   f1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y2)[i] = 0);
}
}	double   if1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_y2)[i] = 0);
}
}	double   df0_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_y2)[i] = 0);
}
}	double   dif1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_y2)[i] = 0);
}
}	double   f0_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z2)[i] = 0);
}
}	double   f1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z2)[i] = 0);
}
}	double   if1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_z2)[i] = 0);
}
}	double   df0_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_z2)[i] = 0);
}
}	double   dif1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_z2)[i] = 0);
}
}{
	int  ixx0 = ((	(  xx0 >= Midx )
)?(1):(0)) ;

	int  ixy0 = ((	(  xy0 >= Midy )
)?(1):(0)) ;

	int  ixz0 = ((	(  xz0 >= Midz )
)?(1):(0)) ;

	int  ixx1 = ((	(  xx1 >= Midx )
)?(1):(0)) ;

	int  ixy1 = ((	(  xy1 >= Midy )
)?(1):(0)) ;

	int  ixz1 = ((	(  xz1 >= Midz )
)?(1):(0)) ;

}((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((f0_x1)[	(  0 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_x1)[	(  0 + ixx1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((if1_x1)[	(  0 + ixx1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_x1)[	(  1 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_x1)[	(  1 + ixx1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((if1_x1)[	(  1 + ixx1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_x1)[	(  2 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_x1)[	(  2 + ixx1 )
] = 	(  5.00000000000000000e-01 * rx1 )
);
((if1_x1)[	(  2 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[	(  3 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[	(  0 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_y1)[	(  0 + ixy1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((if1_y1)[	(  0 + ixy1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_y1)[	(  1 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_y1)[	(  1 + ixy1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((if1_y1)[	(  1 + ixy1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_y1)[	(  2 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_y1)[	(  2 + ixy1 )
] = 	(  5.00000000000000000e-01 * ry1 )
);
((if1_y1)[	(  2 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[	(  3 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[	(  0 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_z1)[	(  0 + ixz1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((if1_z1)[	(  0 + ixz1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_z1)[	(  1 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_z1)[	(  1 + ixz1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((if1_z1)[	(  1 + ixz1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_z1)[	(  2 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_z1)[	(  2 + ixz1 )
] = 	(  5.00000000000000000e-01 * rz1 )
);
((if1_z1)[	(  2 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[	(  3 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
{
	double  maxerr = 0.00000000000000000e+00 ;

	double  RPL00 ;

	double  RPL10 ;

	double  RPL20 ;

	double   RES  [3];
	double   L_RES  [3];
	double   JAC  [9];
	double   IJAC  [9];
	double  simd_zero = 0.00000000000000000e+00 ;

{
	long  z ;

	for ((z = 0) ; 	(  z < 32 )
 ; (z = 	(  z + 1 )
))
	{
{
	double  xx2 = X2 ;

	double  xy2 = Y2 ;

	double  xz2 = Z2 ;

	double  Midx2 = 	floor ( xx2 )
 ;

	double  Midy2 = 	floor ( xy2 )
 ;

	double  Midz2 = 	floor ( xz2 )
 ;

	double  rx2 = 	(  xx2 - Midx2 )
 ;

	double  ry2 = 	(  xy2 - Midy2 )
 ;

	double  rz2 = 	(  xz2 - Midz2 )
 ;

(RPL00 = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
);
(RPL10 = 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
(RPL20 = 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * RPL10 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 ;

1;
}) * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * RPL10 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
);
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_z2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_z2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_z2)[i] = 0);
}
}((if1_x2)[0] = 1);
((if1_x2)[1] = 1);
((if1_y2)[0] = 1);
((if1_y2)[1] = 1);
((if1_z2)[0] = 1);
((if1_z2)[1] = 1);
	double  ixx2 = 	(  xx2 >= Midx )
 ;

	double  ixy2 = 	(  xy2 >= Midy )
 ;

	double  ixz2 = 	(  xz2 >= Midz )
 ;

	double  f0_0x2_nv_bac ;

(f0_0x2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_0x2_nv_bac ;

(df0_0x2_nv_bac = 	(  -5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
	double  dif1_0x2_nv_bac ;

(dif1_0x2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
	double  f1_0x2_nv_bac ;

(f1_0x2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
	double  if1_0x2_nv_bac ;

(if1_0x2_nv_bac = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
	double  f0_1x2_nv_bac ;

(f0_1x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
	double  df0_1x2_nv_bac ;

(df0_1x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
);
	double  dif1_1x2_nv_bac ;

(dif1_1x2_nv_bac = 	(  	(  5.00000000000000000e-01 * rx2 )
 + 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * rx2 )
 )
 )
 )
);
	double  f1_1x2_nv_bac ;

(f1_1x2_nv_bac = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
);
	double  if1_1x2_nv_bac ;

(if1_1x2_nv_bac = 	(  	(  2.50000000000000000e-01 * ({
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
	double  f0_2x2_nv_bac ;

(f0_2x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
	double  df0_2x2_nv_bac ;

(df0_2x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * rx2 )
 )
 )
);
	double  dif1_2x2_nv_bac ;

(dif1_2x2_nv_bac = 	(  5.00000000000000000e-01 * rx2 )
);
	double  f1_2x2_nv_bac ;

(f1_2x2_nv_bac = 	(  5.00000000000000000e-01 * rx2 )
);
	double  if1_2x2_nv_bac ;

(if1_2x2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  f0_3x2_nv_bac ;

(f0_3x2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_3x2_nv_bac ;

(df0_3x2_nv_bac = 	(  5.00000000000000000e-01 * rx2 )
);
	double  f0_0y2_nv_bac ;

(f0_0y2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_0y2_nv_bac ;

(df0_0y2_nv_bac = 	(  -5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
	double  dif1_0y2_nv_bac ;

(dif1_0y2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
	double  f1_0y2_nv_bac ;

(f1_0y2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
	double  if1_0y2_nv_bac ;

(if1_0y2_nv_bac = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
	double  f0_1y2_nv_bac ;

(f0_1y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
	double  df0_1y2_nv_bac ;

(df0_1y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
);
	double  dif1_1y2_nv_bac ;

(dif1_1y2_nv_bac = 	(  	(  5.00000000000000000e-01 * ry2 )
 + 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * ry2 )
 )
 )
 )
);
	double  f1_1y2_nv_bac ;

(f1_1y2_nv_bac = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
);
	double  if1_1y2_nv_bac ;

(if1_1y2_nv_bac = 	(  	(  2.50000000000000000e-01 * ({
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
	double  f0_2y2_nv_bac ;

(f0_2y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
	double  df0_2y2_nv_bac ;

(df0_2y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * ry2 )
 )
 )
);
	double  dif1_2y2_nv_bac ;

(dif1_2y2_nv_bac = 	(  5.00000000000000000e-01 * ry2 )
);
	double  f1_2y2_nv_bac ;

(f1_2y2_nv_bac = 	(  5.00000000000000000e-01 * ry2 )
);
	double  if1_2y2_nv_bac ;

(if1_2y2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  f0_3y2_nv_bac ;

(f0_3y2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_3y2_nv_bac ;

(df0_3y2_nv_bac = 	(  5.00000000000000000e-01 * ry2 )
);
	double  f0_0z2_nv_bac ;

(f0_0z2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_0z2_nv_bac ;

(df0_0z2_nv_bac = 	(  -5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
	double  dif1_0z2_nv_bac ;

(dif1_0z2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
	double  f1_0z2_nv_bac ;

(f1_0z2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
	double  if1_0z2_nv_bac ;

(if1_0z2_nv_bac = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
	double  f0_1z2_nv_bac ;

(f0_1z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
	double  df0_1z2_nv_bac ;

(df0_1z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
);
	double  dif1_1z2_nv_bac ;

(dif1_1z2_nv_bac = 	(  	(  5.00000000000000000e-01 * rz2 )
 + 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * rz2 )
 )
 )
 )
);
	double  f1_1z2_nv_bac ;

(f1_1z2_nv_bac = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
);
	double  if1_1z2_nv_bac ;

(if1_1z2_nv_bac = 	(  	(  2.50000000000000000e-01 * ({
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
	double  f0_2z2_nv_bac ;

(f0_2z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
	double  df0_2z2_nv_bac ;

(df0_2z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * rz2 )
 )
 )
);
	double  dif1_2z2_nv_bac ;

(dif1_2z2_nv_bac = 	(  5.00000000000000000e-01 * rz2 )
);
	double  f1_2z2_nv_bac ;

(f1_2z2_nv_bac = 	(  5.00000000000000000e-01 * rz2 )
);
	double  if1_2z2_nv_bac ;

(if1_2z2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  f0_3z2_nv_bac ;

(f0_3z2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_3z2_nv_bac ;

(df0_3z2_nv_bac = 	(  5.00000000000000000e-01 * rz2 )
);
((f0_x2)[0] = 	(  	(  ixx2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f0_0x2_nv_bac )
 )
);
((df0_x2)[0] = 	(  	(  ixx2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * df0_0x2_nv_bac )
 )
);
((dif1_x2)[0] = 	(  	(  ixx2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * dif1_0x2_nv_bac )
 )
);
((f1_x2)[0] = 	(  	(  ixx2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f1_0x2_nv_bac )
 )
);
((if1_x2)[0] = 	(  	(  ixx2 * 1.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * if1_0x2_nv_bac )
 )
);
((f0_x2)[1] = 	(  	(  ixx2 * f0_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f0_1x2_nv_bac )
 )
);
((df0_x2)[1] = 	(  	(  ixx2 * df0_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * df0_1x2_nv_bac )
 )
);
((dif1_x2)[1] = 	(  	(  ixx2 * dif1_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * dif1_1x2_nv_bac )
 )
);
((f1_x2)[1] = 	(  	(  ixx2 * f1_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f1_1x2_nv_bac )
 )
);
((if1_x2)[1] = 	(  	(  ixx2 * if1_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * if1_1x2_nv_bac )
 )
);
((f0_x2)[2] = 	(  	(  ixx2 * f0_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f0_2x2_nv_bac )
 )
);
((df0_x2)[2] = 	(  	(  ixx2 * df0_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * df0_2x2_nv_bac )
 )
);
((dif1_x2)[2] = 	(  	(  ixx2 * dif1_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * dif1_2x2_nv_bac )
 )
);
((f1_x2)[2] = 	(  	(  ixx2 * f1_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f1_2x2_nv_bac )
 )
);
((if1_x2)[2] = 	(  	(  ixx2 * if1_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * if1_2x2_nv_bac )
 )
);
((f0_x2)[3] = 	(  	(  ixx2 * f0_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f0_3x2_nv_bac )
 )
);
((df0_x2)[3] = 	(  	(  ixx2 * df0_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * df0_3x2_nv_bac )
 )
);
((dif1_x2)[3] = 	(  	(  ixx2 * dif1_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((f1_x2)[3] = 	(  	(  ixx2 * f1_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((if1_x2)[3] = 	(  	(  ixx2 * if1_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((f0_x2)[4] = 	(  	(  ixx2 * f0_3x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((df0_x2)[4] = 	(  	(  ixx2 * df0_3x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((f0_y2)[0] = 	(  	(  ixy2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f0_0y2_nv_bac )
 )
);
((df0_y2)[0] = 	(  	(  ixy2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * df0_0y2_nv_bac )
 )
);
((dif1_y2)[0] = 	(  	(  ixy2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * dif1_0y2_nv_bac )
 )
);
((f1_y2)[0] = 	(  	(  ixy2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f1_0y2_nv_bac )
 )
);
((if1_y2)[0] = 	(  	(  ixy2 * 1.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * if1_0y2_nv_bac )
 )
);
((f0_y2)[1] = 	(  	(  ixy2 * f0_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f0_1y2_nv_bac )
 )
);
((df0_y2)[1] = 	(  	(  ixy2 * df0_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * df0_1y2_nv_bac )
 )
);
((dif1_y2)[1] = 	(  	(  ixy2 * dif1_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * dif1_1y2_nv_bac )
 )
);
((f1_y2)[1] = 	(  	(  ixy2 * f1_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f1_1y2_nv_bac )
 )
);
((if1_y2)[1] = 	(  	(  ixy2 * if1_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * if1_1y2_nv_bac )
 )
);
((f0_y2)[2] = 	(  	(  ixy2 * f0_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f0_2y2_nv_bac )
 )
);
((df0_y2)[2] = 	(  	(  ixy2 * df0_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * df0_2y2_nv_bac )
 )
);
((dif1_y2)[2] = 	(  	(  ixy2 * dif1_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * dif1_2y2_nv_bac )
 )
);
((f1_y2)[2] = 	(  	(  ixy2 * f1_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f1_2y2_nv_bac )
 )
);
((if1_y2)[2] = 	(  	(  ixy2 * if1_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * if1_2y2_nv_bac )
 )
);
((f0_y2)[3] = 	(  	(  ixy2 * f0_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f0_3y2_nv_bac )
 )
);
((df0_y2)[3] = 	(  	(  ixy2 * df0_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * df0_3y2_nv_bac )
 )
);
((dif1_y2)[3] = 	(  	(  ixy2 * dif1_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((f1_y2)[3] = 	(  	(  ixy2 * f1_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((if1_y2)[3] = 	(  	(  ixy2 * if1_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((f0_y2)[4] = 	(  	(  ixy2 * f0_3y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((df0_y2)[4] = 	(  	(  ixy2 * df0_3y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((f0_z2)[0] = 	(  	(  ixz2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f0_0z2_nv_bac )
 )
);
((df0_z2)[0] = 	(  	(  ixz2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * df0_0z2_nv_bac )
 )
);
((dif1_z2)[0] = 	(  	(  ixz2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * dif1_0z2_nv_bac )
 )
);
((f1_z2)[0] = 	(  	(  ixz2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f1_0z2_nv_bac )
 )
);
((if1_z2)[0] = 	(  	(  ixz2 * 1.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * if1_0z2_nv_bac )
 )
);
((f0_z2)[1] = 	(  	(  ixz2 * f0_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f0_1z2_nv_bac )
 )
);
((df0_z2)[1] = 	(  	(  ixz2 * df0_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * df0_1z2_nv_bac )
 )
);
((dif1_z2)[1] = 	(  	(  ixz2 * dif1_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * dif1_1z2_nv_bac )
 )
);
((f1_z2)[1] = 	(  	(  ixz2 * f1_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f1_1z2_nv_bac )
 )
);
((if1_z2)[1] = 	(  	(  ixz2 * if1_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * if1_1z2_nv_bac )
 )
);
((f0_z2)[2] = 	(  	(  ixz2 * f0_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f0_2z2_nv_bac )
 )
);
((df0_z2)[2] = 	(  	(  ixz2 * df0_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * df0_2z2_nv_bac )
 )
);
((dif1_z2)[2] = 	(  	(  ixz2 * dif1_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * dif1_2z2_nv_bac )
 )
);
((f1_z2)[2] = 	(  	(  ixz2 * f1_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f1_2z2_nv_bac )
 )
);
((if1_z2)[2] = 	(  	(  ixz2 * if1_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * if1_2z2_nv_bac )
 )
);
((f0_z2)[3] = 	(  	(  ixz2 * f0_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f0_3z2_nv_bac )
 )
);
((df0_z2)[3] = 	(  	(  ixz2 * df0_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * df0_3z2_nv_bac )
 )
);
((dif1_z2)[3] = 	(  	(  ixz2 * dif1_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
((f1_z2)[3] = 	(  	(  ixz2 * f1_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
((if1_z2)[3] = 	(  	(  ixz2 * if1_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
((f0_z2)[4] = 	(  	(  ixz2 * f0_3z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
((df0_z2)[4] = 	(  	(  ixz2 * df0_3z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
}((RES)[0] = 	(  	(  	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 + res_0 )
 + simd_zero )
);
{
	double  B1z_intxX1Y1Z1X2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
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
}(B1z_intxX1Y1Z1X2 = sum0);
}((RES)[1] = 	(  	(  	(  	(  -1.00000000000000000e+00 * 	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * B1z_intxX1Y1Z1X2 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 + res_1 )
 + simd_zero )
);
}{
	double  B1x_intyX2Y1Z1Y2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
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
}(B1x_intyX2Y1Z1Y2 = sum0);
}	double  B1y_intxX1Y1Z1X2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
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
}(B1y_intxX1Y1Z1X2 = sum0);
}((RES)[2] = 	(  	(  	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * 	(  B1y_intxX1Y1Z1X2 + 	(  -1.00000000000000000e+00 * B1x_intyX2Y1Z1Y2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 + res_2 )
 + simd_zero )
);
}(maxerr = 0);
{
	long  i ;

	for ((i = 0) ; 	(  i < 3 )
 ; (i = 	(  i + 1 )
))
	{
	double  absvalv = 	fabs ( (RES)[i] )
 ;

	double  absval = absvalv ;

(maxerr = ((	(  absval > maxerr )
)?(absval):(maxerr)));
}
}	if (  	(  maxerr < Solve_Err )
  ){  
		break;

	}else{
		0;

	 }

((JAC)[0] = 	(  	(  	(  2.50000000000000000e-01 * 	(  Mass * 	(  	(  	(  -2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 + simd_zero )
);
{
	double  B1z_intx_xX1Y1Z1X2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z1)[xyzz] * 	(  (dif1_x2)[xyzx] * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}(B1z_intx_xX1Y1Z1X2 = sum0);
}((JAC)[1] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * B1z_intx_xX1Y1Z1X2 )
 )
 )
 + 	(  	(  5.00000000000000000e-01 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  -2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 )
 )
 + simd_zero )
);
}{
	double  B1x_inty_xX2Y1Z1Y2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (df0_x2)[xyzx] * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}(B1x_inty_xX2Y1Z1Y2 = sum0);
}	double  B1y_intx_xX1Y1Z1X2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  (dif1_x2)[xyzx] * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}(B1y_intx_xX1Y1Z1X2 = sum0);
}((JAC)[2] = 	(  	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * 	(  B1y_intx_xX1Y1Z1X2 + 	(  -1.00000000000000000e+00 * B1x_inty_xX2Y1Z1Y2 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  	(  -2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 + simd_zero )
);
}((JAC)[3] = 	(  	(  	(  -5.00000000000000000e-01 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 + 	(  1.00000000000000000e+00 * 	(  Mass * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 )
 + simd_zero )
);
((JAC)[4] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 + simd_zero )
);
{
	double  B1x_inty_yX2Y1Z1Y2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x2)[xyzx] * 	(  (dif1_y2)[xyzy] * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}(B1x_inty_yX2Y1Z1Y2 = sum0);
}((JAC)[5] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * B1x_inty_yX2Y1Z1Y2 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 )
 )
 + simd_zero )
);
}((JAC)[6] = 	(  	(  -5.00000000000000000e-01 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 + simd_zero )
);
((JAC)[7] = 	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 )
 + simd_zero )
);
((JAC)[8] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 + simd_zero )
);
{
	double  r00 = (JAC)[0] ;

	double  r10 = (JAC)[3] ;

	double  r20 = (JAC)[6] ;

	double  r01 = (JAC)[1] ;

	double  r11 = (JAC)[4] ;

	double  r21 = (JAC)[7] ;

	double  r02 = (JAC)[2] ;

	double  r12 = (JAC)[5] ;

	double  r22 = (JAC)[8] ;

	double  jactmp = 	(  1 / 	(  	(  r02 * 	(  	(  -1.00000000000000000e+00 * 	(  r11 * r20 )
 )
 + 	(  r10 * r21 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  r01 * 	(  	(  -1.00000000000000000e+00 * 	(  r12 * r20 )
 )
 + 	(  r10 * r22 )
 )
 )
 )
 + 	(  r00 * 	(  	(  -1.00000000000000000e+00 * 	(  r12 * r21 )
 )
 + 	(  r11 * r22 )
 )
 )
 )
 )
 )
 ;

((IJAC)[0] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r12 * r21 )
 )
 + 	(  r11 * r22 )
 )
 )
);
((IJAC)[3] = 	(  jactmp * 	(  	(  r12 * r20 )
 + 	(  -1.00000000000000000e+00 * 	(  r10 * r22 )
 )
 )
 )
);
((IJAC)[6] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r11 * r20 )
 )
 + 	(  r10 * r21 )
 )
 )
);
((IJAC)[1] = 	(  jactmp * 	(  	(  r02 * r21 )
 + 	(  -1.00000000000000000e+00 * 	(  r01 * r22 )
 )
 )
 )
);
((IJAC)[4] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r02 * r20 )
 )
 + 	(  r00 * r22 )
 )
 )
);
((IJAC)[7] = 	(  jactmp * 	(  	(  r01 * r20 )
 + 	(  -1.00000000000000000e+00 * 	(  r00 * r21 )
 )
 )
 )
);
((IJAC)[2] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r02 * r11 )
 )
 + 	(  r01 * r12 )
 )
 )
);
((IJAC)[5] = 	(  jactmp * 	(  	(  r02 * r10 )
 + 	(  -1.00000000000000000e+00 * 	(  r00 * r12 )
 )
 )
 )
);
((IJAC)[8] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r01 * r10 )
 )
 + 	(  r00 * r11 )
 )
 )
);
}((L_RES)[0] = 	(  	(  (IJAC)[0] * (RES)[0] )
 + 	(  	(  (IJAC)[1] * (RES)[1] )
 + 	(  (IJAC)[2] * (RES)[2] )
 )
 )
);
((L_RES)[1] = 	(  	(  (IJAC)[3] * (RES)[0] )
 + 	(  	(  (IJAC)[4] * (RES)[1] )
 + 	(  (IJAC)[5] * (RES)[2] )
 )
 )
);
((L_RES)[2] = 	(  	(  (IJAC)[6] * (RES)[0] )
 + 	(  	(  (IJAC)[7] * (RES)[1] )
 + 	(  (IJAC)[8] * (RES)[2] )
 )
 )
);
(X2 = 	(  X2 - (L_RES)[0] )
);
(Y2 = 	(  Y2 - (L_RES)[1] )
);
(Z2 = 	(  Z2 - (L_RES)[2] )
);
}
}}((	(  local_particle_head + 	(  g * 6 )
 )
)[0] = 	(  X2 + 5.00000000000000000e-01 )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[1] = 	(  Y2 + 5.00000000000000000e-01 )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[2] = 	(  Z2 + 5.00000000000000000e-01 )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[3] = 	(  	(  X2 - xx1 )
 / Deltat )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[4] = 	(  	(  Y2 - xy1 )
 / Deltat )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[5] = 	(  	(  Z2 - xz1 )
 / Deltat )
);
{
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

	double  Jx ;

	double  Jy ;

	double  Jz ;

(Jx = 	(  grid_geo_x * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * 	(  (f0_y1)[xyzy] * (f0_z1)[xyzz] )
 )
 )
);
(Jy = 	(  grid_geo_y * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * 	(  (f0_x2)[xyzx] * (f0_z1)[xyzz] )
 )
 )
);
(Jz = 	(  grid_geo_z * 	(  	(  (if1_z2)[xyzz] - (if1_z1)[xyzz] )
 * 	(  (f0_x2)[xyzx] * (f0_y2)[xyzy] )
 )
 )
);
((shJ1)[	(  	(  	(  	(  3 * allidx )
 + 0 )
 * IDX_LOCAL_XLEN )
 + __idx )
] = 	(  (shJ1)[	(  	(  	(  	(  3 * allidx )
 + 0 )
 * IDX_LOCAL_XLEN )
 + __idx )
] + 	(  	(  Tori_X0 / 	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 )
 * 	(  Charge0 * Jx )
 )
 )
);
((shJ1)[	(  	(  	(  	(  3 * allidx )
 + 1 )
 * IDX_LOCAL_XLEN )
 + __idx )
] = 	(  (shJ1)[	(  	(  	(  	(  3 * allidx )
 + 1 )
 * IDX_LOCAL_XLEN )
 + __idx )
] + 	(  	(  	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 / Tori_X0 )
 * 	(  Charge0 * Jy )
 )
 )
);
((shJ1)[	(  	(  	(  	(  3 * allidx )
 + 2 )
 * IDX_LOCAL_XLEN )
 + __idx )
] = 	(  (shJ1)[	(  	(  	(  	(  3 * allidx )
 + 2 )
 * IDX_LOCAL_XLEN )
 + __idx )
] + 	(  	(  Tori_X0 / 	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 )
 * 	(  Charge0 * Jz )
 )
 )
);
}
}}
}}
}}}
}{
	long  g ;

	for ((g = 0) ; 	(  g < numcp )
 ; (g = 	(  g + 1 )
))
	{
}
}{
	long  inner_step ;

	for ((inner_step = 0) ; 	(  inner_step < numcp )
 ; (inner_step = 	(  inner_step + 1 )
))
	{
{
	long  inner_g ;

	for ((inner_g = 0) ; 	(  inner_g < 6 )
 ; (inner_g = 	(  inner_g + 1 )
))
	{
((	(  	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
 + 	(  iba_tmp * 6 )
 )
)[	(  	(  inner_step * 6 )
 + inner_g )
] = (	(  local_particle_head + 	(  0 * 6 )
 )
)[	(  	(  inner_step * 6 )
 + inner_g )
]);
}
}}
}0;
}
}{
	long  lg = 0 ;

	__syncthreads (  )
;
	for (lg=0 ; 	(  	(  lg + __idx )
 < 375 )
 ; (lg = 	(  lg + __xlen )
))
	{
	double  inctmp = 0 ;

{
	long  i ;

	for ((i = 0) ; 	(  i < IDX_LOCAL_XLEN )
 ; (i = 	(  i + 1 )
))
	{
(inctmp = 	(  inctmp + (shJ1)[	(  	(  	(  lg + __idx )
 * IDX_LOCAL_XLEN )
 + i )
] )
);
}
}((shJ0)[	(  lg + __idx )
] = 	(  (shJ0)[	(  lg + __idx )
] + inctmp )
);
}
	__syncthreads (  )
;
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
			double  DELTAT = Deltat ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

	double  XO = (xoffset)[__idy] ;

	int  Midx = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[0] )
):(mdx)) ;

	int  Midy = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[1] )
):(mdy)) ;

	int  Midz = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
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

	int  Bidx = 	(  Midx - 2 )
 ;

	int  Bidy = 	(  Midy - 2 )
 ;

	int  Bidz = 	(  Midz - 2 )
 ;

	double  Mass = 1.00000000000000000e+00 ;

	double  Charge = 	(  Charge0 / Mass0 )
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
	long  MYGEN233 = 0 ;

	for (0 ; 	(  MYGEN233 < 	(  3 * 5 )
 )
 ; (MYGEN233 = 	(  MYGEN233 + __xlen )
))
	{
	int  ridx = 	(  MYGEN233 + __idx )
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
	long  MYGEN235 = 0 ;

	for (0 ; 	(  MYGEN235 < 	(  3 * 5 )
 )
 ; (MYGEN235 = 	(  MYGEN235 + __xlen )
))
	{
	int  ridx = 	(  MYGEN235 + __idx )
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
	long  MYGEN237 = 0 ;

	for (0 ; 	(  MYGEN237 < 	(  3 * 5 )
 )
 ; (MYGEN237 = 	(  MYGEN237 + __xlen )
))
	{
	int  ridx = 	(  MYGEN237 + __idx )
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
	long  MYGEN239 = 0 ;

	for (0 ; 	(  MYGEN239 < 	(  3 * 5 )
 )
 ; (MYGEN239 = 	(  MYGEN239 + __xlen )
))
	{
	int  ridx = 	(  MYGEN239 + __idx )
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
	long  lg ;

	for ((lg = 0) ; 	(  lg < 375 )
 ; (lg = 	(  lg + 1 )
))
	{
((shJ1)[	(  	(  lg * IDX_LOCAL_XLEN )
 + __idx )
] = 0);
}
}	__syncthreads (  )
;
	__syncthreads (  )
;
{
	long  gMYGEN241 = 0 ;

	for (0 ; 	(  	(  gMYGEN241 + 	(  __idx * 1 )
 )
 < load0 )
 ; (gMYGEN241 = 	(  gMYGEN241 + 	(  1 * __xlen )
 )
))
	{
	long  iba_tmp = 	(  	(  __idx * 1 )
 + gMYGEN241 )
 ;

	long  numcp = 1 ;

	double   local_particle_head  [	(  1 * 6 )
];
{
{
	long  inner_step ;

	for ((inner_step = 0) ; 	(  inner_step < numcp )
 ; (inner_step = 	(  inner_step + 1 )
))
	{
{
	long  inner_g ;

	for ((inner_g = 0) ; 	(  inner_g < 6 )
 ; (inner_g = 	(  inner_g + 1 )
))
	{
((	(  local_particle_head + 	(  0 * 6 )
 )
)[	(  	(  inner_step * 6 )
 + inner_g )
] = (	(  	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
 + 	(  iba_tmp * 6 )
 )
)[	(  	(  inner_step * 6 )
 + inner_g )
]);
}
}}
}}	double   a_f  [	(  1 * 3 )
];
0;
{
	long  g ;

	for ((g = 0) ; 	(  g < numcp )
 ; (g = 	(  g + 1 )
))
	{
	double  vx0 = (	(  local_particle_head + 	(  g * 6 )
 )
)[3] ;

	double  vy0 = (	(  local_particle_head + 	(  g * 6 )
 )
)[4] ;

	double  vz0 = (	(  local_particle_head + 	(  g * 6 )
 )
)[5] ;

	double  xx1 = 	(  (	(  local_particle_head + 	(  g * 6 )
 )
)[0] - 5.00000000000000000e-01 )
 ;

	double  xy1 = 	(  (	(  local_particle_head + 	(  g * 6 )
 )
)[1] - 5.00000000000000000e-01 )
 ;

	double  xz1 = 	(  (	(  local_particle_head + 	(  g * 6 )
 )
)[2] - 5.00000000000000000e-01 )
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

	double  Midy0 = 	floor ( xy0 )
 ;

	double  Midz0 = 	floor ( xz0 )
 ;

	double  Midx1 = 	floor ( xx1 )
 ;

	double  Midy1 = 	floor ( xy1 )
 ;

	double  Midz1 = 	floor ( xz1 )
 ;

	double  rx0 = 	(  xx0 - Midx0 )
 ;

	double  ry0 = 	(  xy0 - Midy0 )
 ;

	double  rz0 = 	(  xz0 - Midz0 )
 ;

	double  rx1 = 	(  xx1 - Midx1 )
 ;

	double  ry1 = 	(  xy1 - Midy1 )
 ;

	double  rz1 = 	(  xz1 - Midz1 )
 ;

	double  X0 = xx0 ;

	double  X1 = xx1 ;

	double  Y0 = xy0 ;

	double  Y1 = xy1 ;

	double  Z0 = xz0 ;

	double  Z1 = xz1 ;

	double   f0_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x0)[i] = 0);
}
}	double   f1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x0)[i] = 0);
}
}	double   if1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_x0)[i] = 0);
}
}	double   f0_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y0)[i] = 0);
}
}	double   f1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y0)[i] = 0);
}
}	double   if1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_y0)[i] = 0);
}
}	double   f0_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z0)[i] = 0);
}
}	double   f1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z0)[i] = 0);
}
}	double   if1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_z0)[i] = 0);
}
}	double   f0_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x1)[i] = 0);
}
}	double   f1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x1)[i] = 0);
}
}	double   if1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_x1)[i] = 0);
}
}	double   f0_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y1)[i] = 0);
}
}	double   f1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y1)[i] = 0);
}
}	double   if1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_y1)[i] = 0);
}
}	double   f0_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z1)[i] = 0);
}
}	double   f1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z1)[i] = 0);
}
}	double   if1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_z1)[i] = 0);
}
}	int  ixx0 = ((	(  xx0 >= Midx )
)?(1):(0)) ;

	int  ixy0 = ((	(  xy0 >= Midy )
)?(1):(0)) ;

	int  ixz0 = ((	(  xz0 >= Midz )
)?(1):(0)) ;

	int  ixx1 = ((	(  xx1 >= Midx )
)?(1):(0)) ;

	int  ixy1 = ((	(  xy1 >= Midy )
)?(1):(0)) ;

	int  ixz1 = ((	(  xz1 >= Midz )
)?(1):(0)) ;

((if1_x0)[0] = 1);
((if1_x0)[1] = 1);
((if1_y0)[0] = 1);
((if1_y0)[1] = 1);
((if1_z0)[0] = 1);
((if1_z0)[1] = 1);
((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((f0_x0)[	(  0 + ixx0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_x0)[	(  0 + ixx0 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
);
((if1_x0)[	(  0 + ixx0 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_x0)[	(  1 + ixx0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_x0)[	(  1 + ixx0 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
);
((if1_x0)[	(  1 + ixx0 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_x0)[	(  2 + ixx0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_x0)[	(  2 + ixx0 )
] = 	(  5.00000000000000000e-01 * rx0 )
);
((if1_x0)[	(  2 + ixx0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[	(  3 + ixx0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[	(  0 + ixy0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_y0)[	(  0 + ixy0 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
);
((if1_y0)[	(  0 + ixy0 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_y0)[	(  1 + ixy0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_y0)[	(  1 + ixy0 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
);
((if1_y0)[	(  1 + ixy0 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_y0)[	(  2 + ixy0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_y0)[	(  2 + ixy0 )
] = 	(  5.00000000000000000e-01 * ry0 )
);
((if1_y0)[	(  2 + ixy0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[	(  3 + ixy0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[	(  0 + ixz0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_z0)[	(  0 + ixz0 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
);
((if1_z0)[	(  0 + ixz0 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_z0)[	(  1 + ixz0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_z0)[	(  1 + ixz0 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
);
((if1_z0)[	(  1 + ixz0 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_z0)[	(  2 + ixz0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_z0)[	(  2 + ixz0 )
] = 	(  5.00000000000000000e-01 * rz0 )
);
((if1_z0)[	(  2 + ixz0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[	(  3 + ixz0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[	(  0 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_x1)[	(  0 + ixx1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((if1_x1)[	(  0 + ixx1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_x1)[	(  1 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_x1)[	(  1 + ixx1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((if1_x1)[	(  1 + ixx1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_x1)[	(  2 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_x1)[	(  2 + ixx1 )
] = 	(  5.00000000000000000e-01 * rx1 )
);
((if1_x1)[	(  2 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[	(  3 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[	(  0 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_y1)[	(  0 + ixy1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((if1_y1)[	(  0 + ixy1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_y1)[	(  1 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_y1)[	(  1 + ixy1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((if1_y1)[	(  1 + ixy1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_y1)[	(  2 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_y1)[	(  2 + ixy1 )
] = 	(  5.00000000000000000e-01 * ry1 )
);
((if1_y1)[	(  2 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[	(  3 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[	(  0 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_z1)[	(  0 + ixz1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((if1_z1)[	(  0 + ixz1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_z1)[	(  1 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_z1)[	(  1 + ixz1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((if1_z1)[	(  1 + ixz1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_z1)[	(  2 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_z1)[	(  2 + ixz1 )
] = 	(  5.00000000000000000e-01 * rz1 )
);
((if1_z1)[	(  2 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[	(  3 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  Ex1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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
 + 0 )
] * 	(  (f1_x1)[xyzx] * 	(  (f0_y1)[xyzy] * (f0_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}(Ex1 = sum0);
}	double  Ey1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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
 + 1 )
] * 	(  (f1_y1)[xyzy] * 	(  (f0_x1)[xyzx] * (f0_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}(Ey1 = sum0);
}	double  Ez1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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
 + 2 )
] * 	(  (f1_z1)[xyzz] * 	(  (f0_x1)[xyzx] * (f0_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}(Ez1 = sum0);
}	double  res_0 ;

	double  res_1 ;

	double  res_2 ;

{
	double  B0y_intzX1Y1Z0Z1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB0)[	(  	(  allidx * 3 )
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
}(B0y_intzX1Y1Z0Z1 = sum0);
}	double  B0z_intyX1Y0Z0Y1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB0)[	(  	(  allidx * 3 )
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
}(B0z_intyX1Y0Z0Y1 = sum0);
}(res_0 = 	(  	(  Charge * Ex1 )
 + 	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * 	(  B0z_intyX1Y0Z0Y1 + 	(  -1.00000000000000000e+00 * B0y_intzX1Y1Z0Z1 )
 )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  -2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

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
 )
);
}{
	double  B0x_intzX1Y1Z0Z1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB0)[	(  	(  allidx * 3 )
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
}(B0x_intzX1Y1Z0Z1 = sum0);
}(res_1 = 	(  	(  Charge * Ey1 )
 + 	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * B0x_intzX1Y1Z0Z1 )
 )
 + 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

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
 )
 )
 )
);
}(res_2 = 	(  	(  Charge * Ez1 )
 + 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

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
 )
);
	double  X2 = 	(  	(  2 * xx1 )
 - xx0 )
 ;

	double  Y2 = 	(  	(  2 * xy1 )
 - xy0 )
 ;

	double  Z2 = 	(  	(  2 * xz1 )
 - xz0 )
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
}	double   f1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x2)[i] = 0);
}
}	double   if1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_x2)[i] = 0);
}
}	double   df0_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_x2)[i] = 0);
}
}	double   dif1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_x2)[i] = 0);
}
}	double   f0_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y2)[i] = 0);
}
}	double   f1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y2)[i] = 0);
}
}	double   if1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_y2)[i] = 0);
}
}	double   df0_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_y2)[i] = 0);
}
}	double   dif1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_y2)[i] = 0);
}
}	double   f0_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z2)[i] = 0);
}
}	double   f1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z2)[i] = 0);
}
}	double   if1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_z2)[i] = 0);
}
}	double   df0_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_z2)[i] = 0);
}
}	double   dif1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_z2)[i] = 0);
}
}{
	int  ixx0 = ((	(  xx0 >= Midx )
)?(1):(0)) ;

	int  ixy0 = ((	(  xy0 >= Midy )
)?(1):(0)) ;

	int  ixz0 = ((	(  xz0 >= Midz )
)?(1):(0)) ;

	int  ixx1 = ((	(  xx1 >= Midx )
)?(1):(0)) ;

	int  ixy1 = ((	(  xy1 >= Midy )
)?(1):(0)) ;

	int  ixz1 = ((	(  xz1 >= Midz )
)?(1):(0)) ;

}((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((f0_x1)[	(  0 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_x1)[	(  0 + ixx1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((if1_x1)[	(  0 + ixx1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_x1)[	(  1 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_x1)[	(  1 + ixx1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((if1_x1)[	(  1 + ixx1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_x1)[	(  2 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_x1)[	(  2 + ixx1 )
] = 	(  5.00000000000000000e-01 * rx1 )
);
((if1_x1)[	(  2 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[	(  3 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[	(  0 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_y1)[	(  0 + ixy1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((if1_y1)[	(  0 + ixy1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_y1)[	(  1 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_y1)[	(  1 + ixy1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((if1_y1)[	(  1 + ixy1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_y1)[	(  2 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_y1)[	(  2 + ixy1 )
] = 	(  5.00000000000000000e-01 * ry1 )
);
((if1_y1)[	(  2 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[	(  3 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[	(  0 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_z1)[	(  0 + ixz1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((if1_z1)[	(  0 + ixz1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_z1)[	(  1 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_z1)[	(  1 + ixz1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((if1_z1)[	(  1 + ixz1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_z1)[	(  2 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_z1)[	(  2 + ixz1 )
] = 	(  5.00000000000000000e-01 * rz1 )
);
((if1_z1)[	(  2 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[	(  3 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
{
	double  maxerr = 0.00000000000000000e+00 ;

	double  RPL00 ;

	double  RPL10 ;

	double  RPL20 ;

	double   RES  [3];
	double   L_RES  [3];
	double   JAC  [9];
	double   IJAC  [9];
	double  simd_zero = 0.00000000000000000e+00 ;

{
	long  z ;

	for ((z = 0) ; 	(  z < 32 )
 ; (z = 	(  z + 1 )
))
	{
{
	double  xx2 = X2 ;

	double  xy2 = Y2 ;

	double  xz2 = Z2 ;

	double  Midx2 = 	floor ( xx2 )
 ;

	double  Midy2 = 	floor ( xy2 )
 ;

	double  Midz2 = 	floor ( xz2 )
 ;

	double  rx2 = 	(  xx2 - Midx2 )
 ;

	double  ry2 = 	(  xy2 - Midy2 )
 ;

	double  rz2 = 	(  xz2 - Midz2 )
 ;

(RPL00 = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
);
(RPL10 = 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
(RPL20 = 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * RPL10 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 ;

1;
}) * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * RPL10 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
);
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_z2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_z2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_z2)[i] = 0);
}
}((if1_x2)[0] = 1);
((if1_x2)[1] = 1);
((if1_y2)[0] = 1);
((if1_y2)[1] = 1);
((if1_z2)[0] = 1);
((if1_z2)[1] = 1);
	double  ixx2 = 	(  xx2 >= Midx )
 ;

	double  ixy2 = 	(  xy2 >= Midy )
 ;

	double  ixz2 = 	(  xz2 >= Midz )
 ;

	double  f0_0x2_nv_bac ;

(f0_0x2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_0x2_nv_bac ;

(df0_0x2_nv_bac = 	(  -5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
	double  dif1_0x2_nv_bac ;

(dif1_0x2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
	double  f1_0x2_nv_bac ;

(f1_0x2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
	double  if1_0x2_nv_bac ;

(if1_0x2_nv_bac = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
	double  f0_1x2_nv_bac ;

(f0_1x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
	double  df0_1x2_nv_bac ;

(df0_1x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
);
	double  dif1_1x2_nv_bac ;

(dif1_1x2_nv_bac = 	(  	(  5.00000000000000000e-01 * rx2 )
 + 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * rx2 )
 )
 )
 )
);
	double  f1_1x2_nv_bac ;

(f1_1x2_nv_bac = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
);
	double  if1_1x2_nv_bac ;

(if1_1x2_nv_bac = 	(  	(  2.50000000000000000e-01 * ({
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
	double  f0_2x2_nv_bac ;

(f0_2x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
	double  df0_2x2_nv_bac ;

(df0_2x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * rx2 )
 )
 )
);
	double  dif1_2x2_nv_bac ;

(dif1_2x2_nv_bac = 	(  5.00000000000000000e-01 * rx2 )
);
	double  f1_2x2_nv_bac ;

(f1_2x2_nv_bac = 	(  5.00000000000000000e-01 * rx2 )
);
	double  if1_2x2_nv_bac ;

(if1_2x2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  f0_3x2_nv_bac ;

(f0_3x2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_3x2_nv_bac ;

(df0_3x2_nv_bac = 	(  5.00000000000000000e-01 * rx2 )
);
	double  f0_0y2_nv_bac ;

(f0_0y2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_0y2_nv_bac ;

(df0_0y2_nv_bac = 	(  -5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
	double  dif1_0y2_nv_bac ;

(dif1_0y2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
	double  f1_0y2_nv_bac ;

(f1_0y2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
	double  if1_0y2_nv_bac ;

(if1_0y2_nv_bac = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
	double  f0_1y2_nv_bac ;

(f0_1y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
	double  df0_1y2_nv_bac ;

(df0_1y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
);
	double  dif1_1y2_nv_bac ;

(dif1_1y2_nv_bac = 	(  	(  5.00000000000000000e-01 * ry2 )
 + 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * ry2 )
 )
 )
 )
);
	double  f1_1y2_nv_bac ;

(f1_1y2_nv_bac = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
);
	double  if1_1y2_nv_bac ;

(if1_1y2_nv_bac = 	(  	(  2.50000000000000000e-01 * ({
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
	double  f0_2y2_nv_bac ;

(f0_2y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
	double  df0_2y2_nv_bac ;

(df0_2y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * ry2 )
 )
 )
);
	double  dif1_2y2_nv_bac ;

(dif1_2y2_nv_bac = 	(  5.00000000000000000e-01 * ry2 )
);
	double  f1_2y2_nv_bac ;

(f1_2y2_nv_bac = 	(  5.00000000000000000e-01 * ry2 )
);
	double  if1_2y2_nv_bac ;

(if1_2y2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  f0_3y2_nv_bac ;

(f0_3y2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_3y2_nv_bac ;

(df0_3y2_nv_bac = 	(  5.00000000000000000e-01 * ry2 )
);
	double  f0_0z2_nv_bac ;

(f0_0z2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_0z2_nv_bac ;

(df0_0z2_nv_bac = 	(  -5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
	double  dif1_0z2_nv_bac ;

(dif1_0z2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
	double  f1_0z2_nv_bac ;

(f1_0z2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
	double  if1_0z2_nv_bac ;

(if1_0z2_nv_bac = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
	double  f0_1z2_nv_bac ;

(f0_1z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
	double  df0_1z2_nv_bac ;

(df0_1z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
);
	double  dif1_1z2_nv_bac ;

(dif1_1z2_nv_bac = 	(  	(  5.00000000000000000e-01 * rz2 )
 + 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * rz2 )
 )
 )
 )
);
	double  f1_1z2_nv_bac ;

(f1_1z2_nv_bac = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
);
	double  if1_1z2_nv_bac ;

(if1_1z2_nv_bac = 	(  	(  2.50000000000000000e-01 * ({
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
	double  f0_2z2_nv_bac ;

(f0_2z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
	double  df0_2z2_nv_bac ;

(df0_2z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * rz2 )
 )
 )
);
	double  dif1_2z2_nv_bac ;

(dif1_2z2_nv_bac = 	(  5.00000000000000000e-01 * rz2 )
);
	double  f1_2z2_nv_bac ;

(f1_2z2_nv_bac = 	(  5.00000000000000000e-01 * rz2 )
);
	double  if1_2z2_nv_bac ;

(if1_2z2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  f0_3z2_nv_bac ;

(f0_3z2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_3z2_nv_bac ;

(df0_3z2_nv_bac = 	(  5.00000000000000000e-01 * rz2 )
);
((f0_x2)[0] = 	(  	(  ixx2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f0_0x2_nv_bac )
 )
);
((df0_x2)[0] = 	(  	(  ixx2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * df0_0x2_nv_bac )
 )
);
((dif1_x2)[0] = 	(  	(  ixx2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * dif1_0x2_nv_bac )
 )
);
((f1_x2)[0] = 	(  	(  ixx2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f1_0x2_nv_bac )
 )
);
((if1_x2)[0] = 	(  	(  ixx2 * 1.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * if1_0x2_nv_bac )
 )
);
((f0_x2)[1] = 	(  	(  ixx2 * f0_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f0_1x2_nv_bac )
 )
);
((df0_x2)[1] = 	(  	(  ixx2 * df0_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * df0_1x2_nv_bac )
 )
);
((dif1_x2)[1] = 	(  	(  ixx2 * dif1_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * dif1_1x2_nv_bac )
 )
);
((f1_x2)[1] = 	(  	(  ixx2 * f1_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f1_1x2_nv_bac )
 )
);
((if1_x2)[1] = 	(  	(  ixx2 * if1_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * if1_1x2_nv_bac )
 )
);
((f0_x2)[2] = 	(  	(  ixx2 * f0_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f0_2x2_nv_bac )
 )
);
((df0_x2)[2] = 	(  	(  ixx2 * df0_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * df0_2x2_nv_bac )
 )
);
((dif1_x2)[2] = 	(  	(  ixx2 * dif1_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * dif1_2x2_nv_bac )
 )
);
((f1_x2)[2] = 	(  	(  ixx2 * f1_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f1_2x2_nv_bac )
 )
);
((if1_x2)[2] = 	(  	(  ixx2 * if1_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * if1_2x2_nv_bac )
 )
);
((f0_x2)[3] = 	(  	(  ixx2 * f0_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f0_3x2_nv_bac )
 )
);
((df0_x2)[3] = 	(  	(  ixx2 * df0_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * df0_3x2_nv_bac )
 )
);
((dif1_x2)[3] = 	(  	(  ixx2 * dif1_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((f1_x2)[3] = 	(  	(  ixx2 * f1_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((if1_x2)[3] = 	(  	(  ixx2 * if1_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((f0_x2)[4] = 	(  	(  ixx2 * f0_3x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((df0_x2)[4] = 	(  	(  ixx2 * df0_3x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((f0_y2)[0] = 	(  	(  ixy2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f0_0y2_nv_bac )
 )
);
((df0_y2)[0] = 	(  	(  ixy2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * df0_0y2_nv_bac )
 )
);
((dif1_y2)[0] = 	(  	(  ixy2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * dif1_0y2_nv_bac )
 )
);
((f1_y2)[0] = 	(  	(  ixy2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f1_0y2_nv_bac )
 )
);
((if1_y2)[0] = 	(  	(  ixy2 * 1.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * if1_0y2_nv_bac )
 )
);
((f0_y2)[1] = 	(  	(  ixy2 * f0_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f0_1y2_nv_bac )
 )
);
((df0_y2)[1] = 	(  	(  ixy2 * df0_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * df0_1y2_nv_bac )
 )
);
((dif1_y2)[1] = 	(  	(  ixy2 * dif1_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * dif1_1y2_nv_bac )
 )
);
((f1_y2)[1] = 	(  	(  ixy2 * f1_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f1_1y2_nv_bac )
 )
);
((if1_y2)[1] = 	(  	(  ixy2 * if1_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * if1_1y2_nv_bac )
 )
);
((f0_y2)[2] = 	(  	(  ixy2 * f0_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f0_2y2_nv_bac )
 )
);
((df0_y2)[2] = 	(  	(  ixy2 * df0_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * df0_2y2_nv_bac )
 )
);
((dif1_y2)[2] = 	(  	(  ixy2 * dif1_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * dif1_2y2_nv_bac )
 )
);
((f1_y2)[2] = 	(  	(  ixy2 * f1_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f1_2y2_nv_bac )
 )
);
((if1_y2)[2] = 	(  	(  ixy2 * if1_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * if1_2y2_nv_bac )
 )
);
((f0_y2)[3] = 	(  	(  ixy2 * f0_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f0_3y2_nv_bac )
 )
);
((df0_y2)[3] = 	(  	(  ixy2 * df0_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * df0_3y2_nv_bac )
 )
);
((dif1_y2)[3] = 	(  	(  ixy2 * dif1_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((f1_y2)[3] = 	(  	(  ixy2 * f1_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((if1_y2)[3] = 	(  	(  ixy2 * if1_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((f0_y2)[4] = 	(  	(  ixy2 * f0_3y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((df0_y2)[4] = 	(  	(  ixy2 * df0_3y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((f0_z2)[0] = 	(  	(  ixz2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f0_0z2_nv_bac )
 )
);
((df0_z2)[0] = 	(  	(  ixz2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * df0_0z2_nv_bac )
 )
);
((dif1_z2)[0] = 	(  	(  ixz2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * dif1_0z2_nv_bac )
 )
);
((f1_z2)[0] = 	(  	(  ixz2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f1_0z2_nv_bac )
 )
);
((if1_z2)[0] = 	(  	(  ixz2 * 1.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * if1_0z2_nv_bac )
 )
);
((f0_z2)[1] = 	(  	(  ixz2 * f0_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f0_1z2_nv_bac )
 )
);
((df0_z2)[1] = 	(  	(  ixz2 * df0_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * df0_1z2_nv_bac )
 )
);
((dif1_z2)[1] = 	(  	(  ixz2 * dif1_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * dif1_1z2_nv_bac )
 )
);
((f1_z2)[1] = 	(  	(  ixz2 * f1_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f1_1z2_nv_bac )
 )
);
((if1_z2)[1] = 	(  	(  ixz2 * if1_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * if1_1z2_nv_bac )
 )
);
((f0_z2)[2] = 	(  	(  ixz2 * f0_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f0_2z2_nv_bac )
 )
);
((df0_z2)[2] = 	(  	(  ixz2 * df0_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * df0_2z2_nv_bac )
 )
);
((dif1_z2)[2] = 	(  	(  ixz2 * dif1_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * dif1_2z2_nv_bac )
 )
);
((f1_z2)[2] = 	(  	(  ixz2 * f1_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f1_2z2_nv_bac )
 )
);
((if1_z2)[2] = 	(  	(  ixz2 * if1_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * if1_2z2_nv_bac )
 )
);
((f0_z2)[3] = 	(  	(  ixz2 * f0_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f0_3z2_nv_bac )
 )
);
((df0_z2)[3] = 	(  	(  ixz2 * df0_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * df0_3z2_nv_bac )
 )
);
((dif1_z2)[3] = 	(  	(  ixz2 * dif1_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
((f1_z2)[3] = 	(  	(  ixz2 * f1_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
((if1_z2)[3] = 	(  	(  ixz2 * if1_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
((f0_z2)[4] = 	(  	(  ixz2 * f0_3z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
((df0_z2)[4] = 	(  	(  ixz2 * df0_3z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
}((RES)[0] = 	(  	(  	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 + res_0 )
 + simd_zero )
);
{
	double  B1z_intxX1Y1Z1X2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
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
}(B1z_intxX1Y1Z1X2 = sum0);
}((RES)[1] = 	(  	(  	(  	(  -1.00000000000000000e+00 * 	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * B1z_intxX1Y1Z1X2 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 + res_1 )
 + simd_zero )
);
}{
	double  B1x_intyX2Y1Z1Y2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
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
}(B1x_intyX2Y1Z1Y2 = sum0);
}	double  B1y_intxX1Y1Z1X2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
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
}(B1y_intxX1Y1Z1X2 = sum0);
}((RES)[2] = 	(  	(  	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * 	(  B1y_intxX1Y1Z1X2 + 	(  -1.00000000000000000e+00 * B1x_intyX2Y1Z1Y2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 + res_2 )
 + simd_zero )
);
}(maxerr = 0);
{
	long  i ;

	for ((i = 0) ; 	(  i < 3 )
 ; (i = 	(  i + 1 )
))
	{
	double  absvalv = 	fabs ( (RES)[i] )
 ;

	double  absval = absvalv ;

(maxerr = ((	(  absval > maxerr )
)?(absval):(maxerr)));
}
}	if (  	(  maxerr < Solve_Err )
  ){  
		break;

	}else{
		0;

	 }

((JAC)[0] = 	(  	(  	(  2.50000000000000000e-01 * 	(  Mass * 	(  	(  	(  -2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 + simd_zero )
);
{
	double  B1z_intx_xX1Y1Z1X2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z1)[xyzz] * 	(  (dif1_x2)[xyzx] * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}(B1z_intx_xX1Y1Z1X2 = sum0);
}((JAC)[1] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * B1z_intx_xX1Y1Z1X2 )
 )
 )
 + 	(  	(  5.00000000000000000e-01 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  -2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 )
 )
 + simd_zero )
);
}{
	double  B1x_inty_xX2Y1Z1Y2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (df0_x2)[xyzx] * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}(B1x_inty_xX2Y1Z1Y2 = sum0);
}	double  B1y_intx_xX1Y1Z1X2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  (dif1_x2)[xyzx] * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}(B1y_intx_xX1Y1Z1X2 = sum0);
}((JAC)[2] = 	(  	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * 	(  B1y_intx_xX1Y1Z1X2 + 	(  -1.00000000000000000e+00 * B1x_inty_xX2Y1Z1Y2 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  	(  -2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 + simd_zero )
);
}((JAC)[3] = 	(  	(  	(  -5.00000000000000000e-01 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 + 	(  1.00000000000000000e+00 * 	(  Mass * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 )
 + simd_zero )
);
((JAC)[4] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 + simd_zero )
);
{
	double  B1x_inty_yX2Y1Z1Y2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x2)[xyzx] * 	(  (dif1_y2)[xyzy] * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}(B1x_inty_yX2Y1Z1Y2 = sum0);
}((JAC)[5] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * B1x_inty_yX2Y1Z1Y2 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 )
 )
 + simd_zero )
);
}((JAC)[6] = 	(  	(  -5.00000000000000000e-01 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 + simd_zero )
);
((JAC)[7] = 	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 )
 + simd_zero )
);
((JAC)[8] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 + simd_zero )
);
{
	double  r00 = (JAC)[0] ;

	double  r10 = (JAC)[3] ;

	double  r20 = (JAC)[6] ;

	double  r01 = (JAC)[1] ;

	double  r11 = (JAC)[4] ;

	double  r21 = (JAC)[7] ;

	double  r02 = (JAC)[2] ;

	double  r12 = (JAC)[5] ;

	double  r22 = (JAC)[8] ;

	double  jactmp = 	(  1 / 	(  	(  r02 * 	(  	(  -1.00000000000000000e+00 * 	(  r11 * r20 )
 )
 + 	(  r10 * r21 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  r01 * 	(  	(  -1.00000000000000000e+00 * 	(  r12 * r20 )
 )
 + 	(  r10 * r22 )
 )
 )
 )
 + 	(  r00 * 	(  	(  -1.00000000000000000e+00 * 	(  r12 * r21 )
 )
 + 	(  r11 * r22 )
 )
 )
 )
 )
 )
 ;

((IJAC)[0] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r12 * r21 )
 )
 + 	(  r11 * r22 )
 )
 )
);
((IJAC)[3] = 	(  jactmp * 	(  	(  r12 * r20 )
 + 	(  -1.00000000000000000e+00 * 	(  r10 * r22 )
 )
 )
 )
);
((IJAC)[6] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r11 * r20 )
 )
 + 	(  r10 * r21 )
 )
 )
);
((IJAC)[1] = 	(  jactmp * 	(  	(  r02 * r21 )
 + 	(  -1.00000000000000000e+00 * 	(  r01 * r22 )
 )
 )
 )
);
((IJAC)[4] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r02 * r20 )
 )
 + 	(  r00 * r22 )
 )
 )
);
((IJAC)[7] = 	(  jactmp * 	(  	(  r01 * r20 )
 + 	(  -1.00000000000000000e+00 * 	(  r00 * r21 )
 )
 )
 )
);
((IJAC)[2] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r02 * r11 )
 )
 + 	(  r01 * r12 )
 )
 )
);
((IJAC)[5] = 	(  jactmp * 	(  	(  r02 * r10 )
 + 	(  -1.00000000000000000e+00 * 	(  r00 * r12 )
 )
 )
 )
);
((IJAC)[8] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r01 * r10 )
 )
 + 	(  r00 * r11 )
 )
 )
);
}((L_RES)[0] = 	(  	(  (IJAC)[0] * (RES)[0] )
 + 	(  	(  (IJAC)[1] * (RES)[1] )
 + 	(  (IJAC)[2] * (RES)[2] )
 )
 )
);
((L_RES)[1] = 	(  	(  (IJAC)[3] * (RES)[0] )
 + 	(  	(  (IJAC)[4] * (RES)[1] )
 + 	(  (IJAC)[5] * (RES)[2] )
 )
 )
);
((L_RES)[2] = 	(  	(  (IJAC)[6] * (RES)[0] )
 + 	(  	(  (IJAC)[7] * (RES)[1] )
 + 	(  (IJAC)[8] * (RES)[2] )
 )
 )
);
(X2 = 	(  X2 - (L_RES)[0] )
);
(Y2 = 	(  Y2 - (L_RES)[1] )
);
(Z2 = 	(  Z2 - (L_RES)[2] )
);
}
}}((	(  local_particle_head + 	(  g * 6 )
 )
)[0] = 	(  X2 + 5.00000000000000000e-01 )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[1] = 	(  Y2 + 5.00000000000000000e-01 )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[2] = 	(  Z2 + 5.00000000000000000e-01 )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[3] = 	(  	(  X2 - xx1 )
 / Deltat )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[4] = 	(  	(  Y2 - xy1 )
 / Deltat )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[5] = 	(  	(  Z2 - xz1 )
 / Deltat )
);
{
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

	double  Jx ;

	double  Jy ;

	double  Jz ;

(Jx = 	(  grid_geo_x * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * 	(  (f0_y1)[xyzy] * (f0_z1)[xyzz] )
 )
 )
);
(Jy = 	(  grid_geo_y * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * 	(  (f0_x2)[xyzx] * (f0_z1)[xyzz] )
 )
 )
);
(Jz = 	(  grid_geo_z * 	(  	(  (if1_z2)[xyzz] - (if1_z1)[xyzz] )
 * 	(  (f0_x2)[xyzx] * (f0_y2)[xyzy] )
 )
 )
);
((shJ1)[	(  	(  	(  	(  3 * allidx )
 + 0 )
 * IDX_LOCAL_XLEN )
 + __idx )
] = 	(  (shJ1)[	(  	(  	(  	(  3 * allidx )
 + 0 )
 * IDX_LOCAL_XLEN )
 + __idx )
] + 	(  	(  Tori_X0 / 	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 )
 * 	(  Charge0 * Jx )
 )
 )
);
((shJ1)[	(  	(  	(  	(  3 * allidx )
 + 1 )
 * IDX_LOCAL_XLEN )
 + __idx )
] = 	(  (shJ1)[	(  	(  	(  	(  3 * allidx )
 + 1 )
 * IDX_LOCAL_XLEN )
 + __idx )
] + 	(  	(  	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 / Tori_X0 )
 * 	(  Charge0 * Jy )
 )
 )
);
((shJ1)[	(  	(  	(  	(  3 * allidx )
 + 2 )
 * IDX_LOCAL_XLEN )
 + __idx )
] = 	(  (shJ1)[	(  	(  	(  	(  3 * allidx )
 + 2 )
 * IDX_LOCAL_XLEN )
 + __idx )
] + 	(  	(  Tori_X0 / 	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 )
 * 	(  Charge0 * Jz )
 )
 )
);
}
}}
}}
}}}
}{
	long  g ;

	for ((g = 0) ; 	(  g < numcp )
 ; (g = 	(  g + 1 )
))
	{
}
}{
	long  inner_step ;

	for ((inner_step = 0) ; 	(  inner_step < numcp )
 ; (inner_step = 	(  inner_step + 1 )
))
	{
{
	long  inner_g ;

	for ((inner_g = 0) ; 	(  inner_g < 6 )
 ; (inner_g = 	(  inner_g + 1 )
))
	{
((	(  	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
 + 	(  iba_tmp * 6 )
 )
)[	(  	(  inner_step * 6 )
 + inner_g )
] = (	(  local_particle_head + 	(  0 * 6 )
 )
)[	(  	(  inner_step * 6 )
 + inner_g )
]);
}
}}
}0;
}
}{
	long  lg = 0 ;

	__syncthreads (  )
;
	for (lg=0 ; 	(  	(  lg + __idx )
 < 375 )
 ; (lg = 	(  lg + __xlen )
))
	{
	double  inctmp = 0 ;

{
	long  i ;

	for ((i = 0) ; 	(  i < IDX_LOCAL_XLEN )
 ; (i = 	(  i + 1 )
))
	{
(inctmp = 	(  inctmp + (shJ1)[	(  	(  	(  lg + __idx )
 * IDX_LOCAL_XLEN )
 + i )
] )
);
}
}((shJ0)[	(  lg + __idx )
] = 	(  (shJ0)[	(  lg + __idx )
] + inctmp )
);
}
	__syncthreads (  )
;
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
#define IDX_LOCAL_XLEN 4
__global__ void  cuda_geo_rel_1st_bwd (double *  inoutput ,int *  xyzw ,double *  cu_cache ,int *  cu_xyzw ,int *  xoffset ,int *  yoffset ,int *  zoffset ,double *  fieldE ,double *  fieldB ,double *  fieldB1 ,double *  FoutJ ,long  XLEN ,long  YLEN ,long  ZLEN ,int  ovlp ,long  numvec ,int  num_ele ,long  grid_cache_len ,long  cu_cache_length ,double  DELTA_X ,double  DELTA_Y ,double  DELTA_Z ,double  Mass0 ,double  Charge0 ,double  Deltat ,double  Tori_X0 ,double  Solve_Err ){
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

	__shared__ double   shB0  [375];
	__shared__ double   shB1  [375];
	__shared__ double   shE0  [375];
	__shared__ double   shJ0  [375];
	__shared__ double   shJ1  [	(  IDX_LOCAL_XLEN * 375 )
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
			double  DELTAT = Deltat ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

	double  XO = (xoffset)[__idy] ;

	int  Midx = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[0] )
):(mdx)) ;

	int  Midy = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
)[1] )
):(mdy)) ;

	int  Midz = ((use_local_particle_position)?(	floor ( (	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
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

	int  Bidx = 	(  Midx - 2 )
 ;

	int  Bidy = 	(  Midy - 2 )
 ;

	int  Bidz = 	(  Midz - 2 )
 ;

	double  Mass = 1.00000000000000000e+00 ;

	double  Charge = 	(  Charge0 / Mass0 )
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
	long  MYGEN250 = 0 ;

	for (0 ; 	(  MYGEN250 < 	(  3 * 5 )
 )
 ; (MYGEN250 = 	(  MYGEN250 + __xlen )
))
	{
	int  ridx = 	(  MYGEN250 + __idx )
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
	long  MYGEN252 = 0 ;

	for (0 ; 	(  MYGEN252 < 	(  3 * 5 )
 )
 ; (MYGEN252 = 	(  MYGEN252 + __xlen )
))
	{
	int  ridx = 	(  MYGEN252 + __idx )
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
	long  MYGEN254 = 0 ;

	for (0 ; 	(  MYGEN254 < 	(  3 * 5 )
 )
 ; (MYGEN254 = 	(  MYGEN254 + __xlen )
))
	{
	int  ridx = 	(  MYGEN254 + __idx )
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
	long  MYGEN256 = 0 ;

	for (0 ; 	(  MYGEN256 < 	(  3 * 5 )
 )
 ; (MYGEN256 = 	(  MYGEN256 + __xlen )
))
	{
	int  ridx = 	(  MYGEN256 + __idx )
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
	long  lg ;

	for ((lg = 0) ; 	(  lg < 375 )
 ; (lg = 	(  lg + 1 )
))
	{
((shJ1)[	(  	(  lg * IDX_LOCAL_XLEN )
 + __idx )
] = 0);
}
}	__syncthreads (  )
;
	__syncthreads (  )
;
{
	long  gMYGEN258 = 0 ;

	for (0 ; 	(  	(  gMYGEN258 + 	(  __idx * 1 )
 )
 < load0 )
 ; (gMYGEN258 = 	(  gMYGEN258 + 	(  1 * __xlen )
 )
))
	{
	long  iba_tmp = 	(  	(  __idx * 1 )
 + gMYGEN258 )
 ;

	long  numcp = 1 ;

	double   local_particle_head  [	(  1 * 6 )
];
{
{
	long  inner_step ;

	for ((inner_step = 0) ; 	(  inner_step < numcp )
 ; (inner_step = 	(  inner_step + 1 )
))
	{
{
	long  inner_g ;

	for ((inner_g = 0) ; 	(  inner_g < 6 )
 ; (inner_g = 	(  inner_g + 1 )
))
	{
((	(  local_particle_head + 	(  0 * 6 )
 )
)[	(  	(  inner_step * 6 )
 + inner_g )
] = (	(  	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
 + 	(  iba_tmp * 6 )
 )
)[	(  	(  inner_step * 6 )
 + inner_g )
]);
}
}}
}}	double   a_f  [	(  1 * 3 )
];
0;
{
	long  g ;

	for ((g = 0) ; 	(  g < numcp )
 ; (g = 	(  g + 1 )
))
	{
	double  vx0 = (	(  local_particle_head + 	(  g * 6 )
 )
)[3] ;

	double  vy0 = (	(  local_particle_head + 	(  g * 6 )
 )
)[4] ;

	double  vz0 = (	(  local_particle_head + 	(  g * 6 )
 )
)[5] ;

	double  xx1 = 	(  (	(  local_particle_head + 	(  g * 6 )
 )
)[0] - 5.00000000000000000e-01 )
 ;

	double  xy1 = 	(  (	(  local_particle_head + 	(  g * 6 )
 )
)[1] - 5.00000000000000000e-01 )
 ;

	double  xz1 = 	(  (	(  local_particle_head + 	(  g * 6 )
 )
)[2] - 5.00000000000000000e-01 )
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

	double  Midy0 = 	floor ( xy0 )
 ;

	double  Midz0 = 	floor ( xz0 )
 ;

	double  Midx1 = 	floor ( xx1 )
 ;

	double  Midy1 = 	floor ( xy1 )
 ;

	double  Midz1 = 	floor ( xz1 )
 ;

	double  rx0 = 	(  xx0 - Midx0 )
 ;

	double  ry0 = 	(  xy0 - Midy0 )
 ;

	double  rz0 = 	(  xz0 - Midz0 )
 ;

	double  rx1 = 	(  xx1 - Midx1 )
 ;

	double  ry1 = 	(  xy1 - Midy1 )
 ;

	double  rz1 = 	(  xz1 - Midz1 )
 ;

	double  X0 = xx0 ;

	double  X1 = xx1 ;

	double  Y0 = xy0 ;

	double  Y1 = xy1 ;

	double  Z0 = xz0 ;

	double  Z1 = xz1 ;

	double   f0_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x0)[i] = 0);
}
}	double   f1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x0)[i] = 0);
}
}	double   if1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_x0)[i] = 0);
}
}	double   f0_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y0)[i] = 0);
}
}	double   f1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y0)[i] = 0);
}
}	double   if1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_y0)[i] = 0);
}
}	double   f0_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z0)[i] = 0);
}
}	double   f1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z0)[i] = 0);
}
}	double   if1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_z0)[i] = 0);
}
}	double   f0_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x1)[i] = 0);
}
}	double   f1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x1)[i] = 0);
}
}	double   if1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_x1)[i] = 0);
}
}	double   f0_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y1)[i] = 0);
}
}	double   f1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y1)[i] = 0);
}
}	double   if1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_y1)[i] = 0);
}
}	double   f0_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z1)[i] = 0);
}
}	double   f1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z1)[i] = 0);
}
}	double   if1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_z1)[i] = 0);
}
}	int  ixx0 = ((	(  xx0 >= Midx )
)?(1):(0)) ;

	int  ixy0 = ((	(  xy0 >= Midy )
)?(1):(0)) ;

	int  ixz0 = ((	(  xz0 >= Midz )
)?(1):(0)) ;

	int  ixx1 = ((	(  xx1 >= Midx )
)?(1):(0)) ;

	int  ixy1 = ((	(  xy1 >= Midy )
)?(1):(0)) ;

	int  ixz1 = ((	(  xz1 >= Midz )
)?(1):(0)) ;

((if1_x0)[0] = 1);
((if1_x0)[1] = 1);
((if1_y0)[0] = 1);
((if1_y0)[1] = 1);
((if1_z0)[0] = 1);
((if1_z0)[1] = 1);
((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((f0_x0)[	(  0 + ixx0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_x0)[	(  0 + ixx0 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
);
((if1_x0)[	(  0 + ixx0 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_x0)[	(  1 + ixx0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_x0)[	(  1 + ixx0 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
);
((if1_x0)[	(  1 + ixx0 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_x0)[	(  2 + ixx0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_x0)[	(  2 + ixx0 )
] = 	(  5.00000000000000000e-01 * rx0 )
);
((if1_x0)[	(  2 + ixx0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[	(  3 + ixx0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[	(  0 + ixy0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_y0)[	(  0 + ixy0 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
);
((if1_y0)[	(  0 + ixy0 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_y0)[	(  1 + ixy0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_y0)[	(  1 + ixy0 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
);
((if1_y0)[	(  1 + ixy0 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_y0)[	(  2 + ixy0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_y0)[	(  2 + ixy0 )
] = 	(  5.00000000000000000e-01 * ry0 )
);
((if1_y0)[	(  2 + ixy0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[	(  3 + ixy0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[	(  0 + ixz0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_z0)[	(  0 + ixz0 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
);
((if1_z0)[	(  0 + ixz0 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_z0)[	(  1 + ixz0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_z0)[	(  1 + ixz0 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
);
((if1_z0)[	(  1 + ixz0 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_z0)[	(  2 + ixz0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_z0)[	(  2 + ixz0 )
] = 	(  5.00000000000000000e-01 * rz0 )
);
((if1_z0)[	(  2 + ixz0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[	(  3 + ixz0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[	(  0 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_x1)[	(  0 + ixx1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((if1_x1)[	(  0 + ixx1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_x1)[	(  1 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_x1)[	(  1 + ixx1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((if1_x1)[	(  1 + ixx1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_x1)[	(  2 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_x1)[	(  2 + ixx1 )
] = 	(  5.00000000000000000e-01 * rx1 )
);
((if1_x1)[	(  2 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[	(  3 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[	(  0 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_y1)[	(  0 + ixy1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((if1_y1)[	(  0 + ixy1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_y1)[	(  1 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_y1)[	(  1 + ixy1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((if1_y1)[	(  1 + ixy1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_y1)[	(  2 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_y1)[	(  2 + ixy1 )
] = 	(  5.00000000000000000e-01 * ry1 )
);
((if1_y1)[	(  2 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[	(  3 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[	(  0 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_z1)[	(  0 + ixz1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((if1_z1)[	(  0 + ixz1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_z1)[	(  1 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_z1)[	(  1 + ixz1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((if1_z1)[	(  1 + ixz1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_z1)[	(  2 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_z1)[	(  2 + ixz1 )
] = 	(  5.00000000000000000e-01 * rz1 )
);
((if1_z1)[	(  2 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[	(  3 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  Ex1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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
 + 0 )
] * 	(  (f1_x1)[xyzx] * 	(  (f0_y1)[xyzy] * (f0_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}(Ex1 = sum0);
}	double  Ey1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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
 + 1 )
] * 	(  (f1_y1)[xyzy] * 	(  (f0_x1)[xyzx] * (f0_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}(Ey1 = sum0);
}	double  Ez1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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
 + 2 )
] * 	(  (f1_z1)[xyzz] * 	(  (f0_x1)[xyzx] * (f0_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}(Ez1 = sum0);
}	double  res_0 ;

	double  res_1 ;

	double  res_2 ;

(res_0 = 	(  	(  Charge * Ex1 )
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  -2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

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
);
{
	double  B0z_intxX0Y1Z1X1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB0)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z1)[xyzz] * 	(  	(  (if1_x1)[xyzx] - (if1_x0)[xyzx] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}(B0z_intxX0Y1Z1X1 = sum0);
}(res_1 = 	(  	(  Charge * Ey1 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * B0z_intxX0Y1Z1X1 )
 )
 )
 + 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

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
 )
 )
 )
);
}{
	double  B0y_intxX0Y1Z1X1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB0)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_x1)[xyzx] - (if1_x0)[xyzx] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}(B0y_intxX0Y1Z1X1 = sum0);
}	double  B0x_intyX0Y0Z1Y1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB0)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x0)[xyzx] * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}(B0x_intyX0Y0Z1Y1 = sum0);
}(res_2 = 	(  	(  Charge * Ez1 )
 + 	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * B0x_intyX0Y0Z1Y1 )
 + B0y_intxX0Y1Z1X1 )
 )
 )
 + 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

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
 )
 )
);
}	double  X2 = 	(  	(  2 * xx1 )
 - xx0 )
 ;

	double  Y2 = 	(  	(  2 * xy1 )
 - xy0 )
 ;

	double  Z2 = 	(  	(  2 * xz1 )
 - xz0 )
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
}	double   f1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x2)[i] = 0);
}
}	double   if1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_x2)[i] = 0);
}
}	double   df0_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_x2)[i] = 0);
}
}	double   dif1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_x2)[i] = 0);
}
}	double   f0_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y2)[i] = 0);
}
}	double   f1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y2)[i] = 0);
}
}	double   if1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_y2)[i] = 0);
}
}	double   df0_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_y2)[i] = 0);
}
}	double   dif1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_y2)[i] = 0);
}
}	double   f0_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z2)[i] = 0);
}
}	double   f1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z2)[i] = 0);
}
}	double   if1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_z2)[i] = 0);
}
}	double   df0_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_z2)[i] = 0);
}
}	double   dif1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_z2)[i] = 0);
}
}{
	int  ixx0 = ((	(  xx0 >= Midx )
)?(1):(0)) ;

	int  ixy0 = ((	(  xy0 >= Midy )
)?(1):(0)) ;

	int  ixz0 = ((	(  xz0 >= Midz )
)?(1):(0)) ;

	int  ixx1 = ((	(  xx1 >= Midx )
)?(1):(0)) ;

	int  ixy1 = ((	(  xy1 >= Midy )
)?(1):(0)) ;

	int  ixz1 = ((	(  xz1 >= Midz )
)?(1):(0)) ;

}((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((f0_x1)[	(  0 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_x1)[	(  0 + ixx1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((if1_x1)[	(  0 + ixx1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_x1)[	(  1 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_x1)[	(  1 + ixx1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((if1_x1)[	(  1 + ixx1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_x1)[	(  2 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_x1)[	(  2 + ixx1 )
] = 	(  5.00000000000000000e-01 * rx1 )
);
((if1_x1)[	(  2 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[	(  3 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[	(  0 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_y1)[	(  0 + ixy1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((if1_y1)[	(  0 + ixy1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_y1)[	(  1 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_y1)[	(  1 + ixy1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((if1_y1)[	(  1 + ixy1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_y1)[	(  2 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_y1)[	(  2 + ixy1 )
] = 	(  5.00000000000000000e-01 * ry1 )
);
((if1_y1)[	(  2 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[	(  3 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[	(  0 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_z1)[	(  0 + ixz1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((if1_z1)[	(  0 + ixz1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_z1)[	(  1 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_z1)[	(  1 + ixz1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((if1_z1)[	(  1 + ixz1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_z1)[	(  2 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_z1)[	(  2 + ixz1 )
] = 	(  5.00000000000000000e-01 * rz1 )
);
((if1_z1)[	(  2 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[	(  3 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
{
	double  maxerr = 0.00000000000000000e+00 ;

	double  RPL00 ;

	double  RPL10 ;

	double  RPL20 ;

	double   RES  [3];
	double   L_RES  [3];
	double   JAC  [9];
	double   IJAC  [9];
	double  simd_zero = 0.00000000000000000e+00 ;

{
	long  z ;

	for ((z = 0) ; 	(  z < 32 )
 ; (z = 	(  z + 1 )
))
	{
{
	double  xx2 = X2 ;

	double  xy2 = Y2 ;

	double  xz2 = Z2 ;

	double  Midx2 = 	floor ( xx2 )
 ;

	double  Midy2 = 	floor ( xy2 )
 ;

	double  Midz2 = 	floor ( xz2 )
 ;

	double  rx2 = 	(  xx2 - Midx2 )
 ;

	double  ry2 = 	(  xy2 - Midy2 )
 ;

	double  rz2 = 	(  xz2 - Midz2 )
 ;

(RPL00 = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
);
(RPL10 = 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
(RPL20 = 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * RPL10 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 ;

1;
}) * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * RPL10 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
);
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_z2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_z2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_z2)[i] = 0);
}
}((if1_x2)[0] = 1);
((if1_x2)[1] = 1);
((if1_y2)[0] = 1);
((if1_y2)[1] = 1);
((if1_z2)[0] = 1);
((if1_z2)[1] = 1);
	double  ixx2 = 	(  xx2 >= Midx )
 ;

	double  ixy2 = 	(  xy2 >= Midy )
 ;

	double  ixz2 = 	(  xz2 >= Midz )
 ;

	double  f0_0x2_nv_bac ;

(f0_0x2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_0x2_nv_bac ;

(df0_0x2_nv_bac = 	(  -5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
	double  dif1_0x2_nv_bac ;

(dif1_0x2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
	double  f1_0x2_nv_bac ;

(f1_0x2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
	double  if1_0x2_nv_bac ;

(if1_0x2_nv_bac = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
	double  f0_1x2_nv_bac ;

(f0_1x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
	double  df0_1x2_nv_bac ;

(df0_1x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
);
	double  dif1_1x2_nv_bac ;

(dif1_1x2_nv_bac = 	(  	(  5.00000000000000000e-01 * rx2 )
 + 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * rx2 )
 )
 )
 )
);
	double  f1_1x2_nv_bac ;

(f1_1x2_nv_bac = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
);
	double  if1_1x2_nv_bac ;

(if1_1x2_nv_bac = 	(  	(  2.50000000000000000e-01 * ({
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
	double  f0_2x2_nv_bac ;

(f0_2x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
	double  df0_2x2_nv_bac ;

(df0_2x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * rx2 )
 )
 )
);
	double  dif1_2x2_nv_bac ;

(dif1_2x2_nv_bac = 	(  5.00000000000000000e-01 * rx2 )
);
	double  f1_2x2_nv_bac ;

(f1_2x2_nv_bac = 	(  5.00000000000000000e-01 * rx2 )
);
	double  if1_2x2_nv_bac ;

(if1_2x2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  f0_3x2_nv_bac ;

(f0_3x2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_3x2_nv_bac ;

(df0_3x2_nv_bac = 	(  5.00000000000000000e-01 * rx2 )
);
	double  f0_0y2_nv_bac ;

(f0_0y2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_0y2_nv_bac ;

(df0_0y2_nv_bac = 	(  -5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
	double  dif1_0y2_nv_bac ;

(dif1_0y2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
	double  f1_0y2_nv_bac ;

(f1_0y2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
	double  if1_0y2_nv_bac ;

(if1_0y2_nv_bac = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
	double  f0_1y2_nv_bac ;

(f0_1y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
	double  df0_1y2_nv_bac ;

(df0_1y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
);
	double  dif1_1y2_nv_bac ;

(dif1_1y2_nv_bac = 	(  	(  5.00000000000000000e-01 * ry2 )
 + 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * ry2 )
 )
 )
 )
);
	double  f1_1y2_nv_bac ;

(f1_1y2_nv_bac = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
);
	double  if1_1y2_nv_bac ;

(if1_1y2_nv_bac = 	(  	(  2.50000000000000000e-01 * ({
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
	double  f0_2y2_nv_bac ;

(f0_2y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
	double  df0_2y2_nv_bac ;

(df0_2y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * ry2 )
 )
 )
);
	double  dif1_2y2_nv_bac ;

(dif1_2y2_nv_bac = 	(  5.00000000000000000e-01 * ry2 )
);
	double  f1_2y2_nv_bac ;

(f1_2y2_nv_bac = 	(  5.00000000000000000e-01 * ry2 )
);
	double  if1_2y2_nv_bac ;

(if1_2y2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  f0_3y2_nv_bac ;

(f0_3y2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_3y2_nv_bac ;

(df0_3y2_nv_bac = 	(  5.00000000000000000e-01 * ry2 )
);
	double  f0_0z2_nv_bac ;

(f0_0z2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_0z2_nv_bac ;

(df0_0z2_nv_bac = 	(  -5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
	double  dif1_0z2_nv_bac ;

(dif1_0z2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
	double  f1_0z2_nv_bac ;

(f1_0z2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
	double  if1_0z2_nv_bac ;

(if1_0z2_nv_bac = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
	double  f0_1z2_nv_bac ;

(f0_1z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
	double  df0_1z2_nv_bac ;

(df0_1z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
);
	double  dif1_1z2_nv_bac ;

(dif1_1z2_nv_bac = 	(  	(  5.00000000000000000e-01 * rz2 )
 + 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * rz2 )
 )
 )
 )
);
	double  f1_1z2_nv_bac ;

(f1_1z2_nv_bac = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
);
	double  if1_1z2_nv_bac ;

(if1_1z2_nv_bac = 	(  	(  2.50000000000000000e-01 * ({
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
	double  f0_2z2_nv_bac ;

(f0_2z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
	double  df0_2z2_nv_bac ;

(df0_2z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * rz2 )
 )
 )
);
	double  dif1_2z2_nv_bac ;

(dif1_2z2_nv_bac = 	(  5.00000000000000000e-01 * rz2 )
);
	double  f1_2z2_nv_bac ;

(f1_2z2_nv_bac = 	(  5.00000000000000000e-01 * rz2 )
);
	double  if1_2z2_nv_bac ;

(if1_2z2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  f0_3z2_nv_bac ;

(f0_3z2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_3z2_nv_bac ;

(df0_3z2_nv_bac = 	(  5.00000000000000000e-01 * rz2 )
);
((f0_x2)[0] = 	(  	(  ixx2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f0_0x2_nv_bac )
 )
);
((df0_x2)[0] = 	(  	(  ixx2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * df0_0x2_nv_bac )
 )
);
((dif1_x2)[0] = 	(  	(  ixx2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * dif1_0x2_nv_bac )
 )
);
((f1_x2)[0] = 	(  	(  ixx2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f1_0x2_nv_bac )
 )
);
((if1_x2)[0] = 	(  	(  ixx2 * 1.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * if1_0x2_nv_bac )
 )
);
((f0_x2)[1] = 	(  	(  ixx2 * f0_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f0_1x2_nv_bac )
 )
);
((df0_x2)[1] = 	(  	(  ixx2 * df0_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * df0_1x2_nv_bac )
 )
);
((dif1_x2)[1] = 	(  	(  ixx2 * dif1_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * dif1_1x2_nv_bac )
 )
);
((f1_x2)[1] = 	(  	(  ixx2 * f1_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f1_1x2_nv_bac )
 )
);
((if1_x2)[1] = 	(  	(  ixx2 * if1_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * if1_1x2_nv_bac )
 )
);
((f0_x2)[2] = 	(  	(  ixx2 * f0_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f0_2x2_nv_bac )
 )
);
((df0_x2)[2] = 	(  	(  ixx2 * df0_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * df0_2x2_nv_bac )
 )
);
((dif1_x2)[2] = 	(  	(  ixx2 * dif1_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * dif1_2x2_nv_bac )
 )
);
((f1_x2)[2] = 	(  	(  ixx2 * f1_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f1_2x2_nv_bac )
 )
);
((if1_x2)[2] = 	(  	(  ixx2 * if1_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * if1_2x2_nv_bac )
 )
);
((f0_x2)[3] = 	(  	(  ixx2 * f0_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f0_3x2_nv_bac )
 )
);
((df0_x2)[3] = 	(  	(  ixx2 * df0_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * df0_3x2_nv_bac )
 )
);
((dif1_x2)[3] = 	(  	(  ixx2 * dif1_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((f1_x2)[3] = 	(  	(  ixx2 * f1_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((if1_x2)[3] = 	(  	(  ixx2 * if1_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((f0_x2)[4] = 	(  	(  ixx2 * f0_3x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((df0_x2)[4] = 	(  	(  ixx2 * df0_3x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((f0_y2)[0] = 	(  	(  ixy2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f0_0y2_nv_bac )
 )
);
((df0_y2)[0] = 	(  	(  ixy2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * df0_0y2_nv_bac )
 )
);
((dif1_y2)[0] = 	(  	(  ixy2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * dif1_0y2_nv_bac )
 )
);
((f1_y2)[0] = 	(  	(  ixy2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f1_0y2_nv_bac )
 )
);
((if1_y2)[0] = 	(  	(  ixy2 * 1.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * if1_0y2_nv_bac )
 )
);
((f0_y2)[1] = 	(  	(  ixy2 * f0_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f0_1y2_nv_bac )
 )
);
((df0_y2)[1] = 	(  	(  ixy2 * df0_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * df0_1y2_nv_bac )
 )
);
((dif1_y2)[1] = 	(  	(  ixy2 * dif1_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * dif1_1y2_nv_bac )
 )
);
((f1_y2)[1] = 	(  	(  ixy2 * f1_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f1_1y2_nv_bac )
 )
);
((if1_y2)[1] = 	(  	(  ixy2 * if1_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * if1_1y2_nv_bac )
 )
);
((f0_y2)[2] = 	(  	(  ixy2 * f0_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f0_2y2_nv_bac )
 )
);
((df0_y2)[2] = 	(  	(  ixy2 * df0_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * df0_2y2_nv_bac )
 )
);
((dif1_y2)[2] = 	(  	(  ixy2 * dif1_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * dif1_2y2_nv_bac )
 )
);
((f1_y2)[2] = 	(  	(  ixy2 * f1_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f1_2y2_nv_bac )
 )
);
((if1_y2)[2] = 	(  	(  ixy2 * if1_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * if1_2y2_nv_bac )
 )
);
((f0_y2)[3] = 	(  	(  ixy2 * f0_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f0_3y2_nv_bac )
 )
);
((df0_y2)[3] = 	(  	(  ixy2 * df0_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * df0_3y2_nv_bac )
 )
);
((dif1_y2)[3] = 	(  	(  ixy2 * dif1_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((f1_y2)[3] = 	(  	(  ixy2 * f1_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((if1_y2)[3] = 	(  	(  ixy2 * if1_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((f0_y2)[4] = 	(  	(  ixy2 * f0_3y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((df0_y2)[4] = 	(  	(  ixy2 * df0_3y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((f0_z2)[0] = 	(  	(  ixz2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f0_0z2_nv_bac )
 )
);
((df0_z2)[0] = 	(  	(  ixz2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * df0_0z2_nv_bac )
 )
);
((dif1_z2)[0] = 	(  	(  ixz2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * dif1_0z2_nv_bac )
 )
);
((f1_z2)[0] = 	(  	(  ixz2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f1_0z2_nv_bac )
 )
);
((if1_z2)[0] = 	(  	(  ixz2 * 1.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * if1_0z2_nv_bac )
 )
);
((f0_z2)[1] = 	(  	(  ixz2 * f0_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f0_1z2_nv_bac )
 )
);
((df0_z2)[1] = 	(  	(  ixz2 * df0_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * df0_1z2_nv_bac )
 )
);
((dif1_z2)[1] = 	(  	(  ixz2 * dif1_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * dif1_1z2_nv_bac )
 )
);
((f1_z2)[1] = 	(  	(  ixz2 * f1_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f1_1z2_nv_bac )
 )
);
((if1_z2)[1] = 	(  	(  ixz2 * if1_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * if1_1z2_nv_bac )
 )
);
((f0_z2)[2] = 	(  	(  ixz2 * f0_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f0_2z2_nv_bac )
 )
);
((df0_z2)[2] = 	(  	(  ixz2 * df0_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * df0_2z2_nv_bac )
 )
);
((dif1_z2)[2] = 	(  	(  ixz2 * dif1_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * dif1_2z2_nv_bac )
 )
);
((f1_z2)[2] = 	(  	(  ixz2 * f1_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f1_2z2_nv_bac )
 )
);
((if1_z2)[2] = 	(  	(  ixz2 * if1_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * if1_2z2_nv_bac )
 )
);
((f0_z2)[3] = 	(  	(  ixz2 * f0_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f0_3z2_nv_bac )
 )
);
((df0_z2)[3] = 	(  	(  ixz2 * df0_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * df0_3z2_nv_bac )
 )
);
((dif1_z2)[3] = 	(  	(  ixz2 * dif1_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
((f1_z2)[3] = 	(  	(  ixz2 * f1_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
((if1_z2)[3] = 	(  	(  ixz2 * if1_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
((f0_z2)[4] = 	(  	(  ixz2 * f0_3z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
((df0_z2)[4] = 	(  	(  ixz2 * df0_3z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
}{
	double  B1z_intyX1Y1Z2Y2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z2)[xyzz] * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}(B1z_intyX1Y1Z2Y2 = sum0);
}	double  B1y_intzX1Y1Z1Z2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_z2)[xyzz] - (if1_z1)[xyzz] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}(B1y_intzX1Y1Z1Z2 = sum0);
}((RES)[0] = 	(  	(  	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * B1y_intzX1Y1Z1Z2 )
 + B1z_intyX1Y1Z2Y2 )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 + res_0 )
 + simd_zero )
);
}{
	double  B1x_intzX1Y1Z1Z2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x1)[xyzx] * 	(  	(  (if1_z2)[xyzz] - (if1_z1)[xyzz] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}(B1x_intzX1Y1Z1Z2 = sum0);
}((RES)[1] = 	(  	(  	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * B1x_intzX1Y1Z1Z2 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 + res_1 )
 + simd_zero )
);
}((RES)[2] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 + res_2 )
 + simd_zero )
);
(maxerr = 0);
{
	long  i ;

	for ((i = 0) ; 	(  i < 3 )
 ; (i = 	(  i + 1 )
))
	{
	double  absvalv = 	fabs ( (RES)[i] )
 ;

	double  absval = absvalv ;

(maxerr = ((	(  absval > maxerr )
)?(absval):(maxerr)));
}
}	if (  	(  maxerr < Solve_Err )
  ){  
		break;

	}else{
		0;

	 }

((JAC)[0] = 	(  	(  	(  2.50000000000000000e-01 * 	(  Mass * 	(  	(  	(  -2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 + simd_zero )
);
((JAC)[1] = 	(  	(  	(  5.00000000000000000e-01 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  -2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 )
 + simd_zero )
);
((JAC)[2] = 	(  	(  5.00000000000000000e-01 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  	(  -2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 + simd_zero )
);
{
	double  B1z_inty_yX1Y1Z2Y2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z2)[xyzz] * 	(  (dif1_y2)[xyzy] * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}(B1z_inty_yX1Y1Z2Y2 = sum0);
}((JAC)[3] = 	(  	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * B1z_inty_yX1Y1Z2Y2 )
 )
 + 	(  	(  -5.00000000000000000e-01 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 + 	(  1.00000000000000000e+00 * 	(  Mass * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 )
 )
 + simd_zero )
);
}((JAC)[4] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 + simd_zero )
);
((JAC)[5] = 	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 )
 + simd_zero )
);
{
	double  B1z_inty_zX1Y1Z2Y2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (df0_z2)[xyzz] * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}(B1z_inty_zX1Y1Z2Y2 = sum0);
}	double  B1y_intz_zX1Y1Z1Z2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  (dif1_z2)[xyzz] * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}(B1y_intz_zX1Y1Z1Z2 = sum0);
}((JAC)[6] = 	(  	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * B1y_intz_zX1Y1Z1Z2 )
 + B1z_inty_zX1Y1Z2Y2 )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 + simd_zero )
);
}{
	double  B1x_intz_zX1Y1Z1Z2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x1)[xyzx] * 	(  (dif1_z2)[xyzz] * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}(B1x_intz_zX1Y1Z1Z2 = sum0);
}((JAC)[7] = 	(  	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * B1x_intz_zX1Y1Z1Z2 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 )
 )
 + simd_zero )
);
}((JAC)[8] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 + simd_zero )
);
{
	double  r00 = (JAC)[0] ;

	double  r10 = (JAC)[3] ;

	double  r20 = (JAC)[6] ;

	double  r01 = (JAC)[1] ;

	double  r11 = (JAC)[4] ;

	double  r21 = (JAC)[7] ;

	double  r02 = (JAC)[2] ;

	double  r12 = (JAC)[5] ;

	double  r22 = (JAC)[8] ;

	double  jactmp = 	(  1 / 	(  	(  r02 * 	(  	(  -1.00000000000000000e+00 * 	(  r11 * r20 )
 )
 + 	(  r10 * r21 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  r01 * 	(  	(  -1.00000000000000000e+00 * 	(  r12 * r20 )
 )
 + 	(  r10 * r22 )
 )
 )
 )
 + 	(  r00 * 	(  	(  -1.00000000000000000e+00 * 	(  r12 * r21 )
 )
 + 	(  r11 * r22 )
 )
 )
 )
 )
 )
 ;

((IJAC)[0] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r12 * r21 )
 )
 + 	(  r11 * r22 )
 )
 )
);
((IJAC)[3] = 	(  jactmp * 	(  	(  r12 * r20 )
 + 	(  -1.00000000000000000e+00 * 	(  r10 * r22 )
 )
 )
 )
);
((IJAC)[6] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r11 * r20 )
 )
 + 	(  r10 * r21 )
 )
 )
);
((IJAC)[1] = 	(  jactmp * 	(  	(  r02 * r21 )
 + 	(  -1.00000000000000000e+00 * 	(  r01 * r22 )
 )
 )
 )
);
((IJAC)[4] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r02 * r20 )
 )
 + 	(  r00 * r22 )
 )
 )
);
((IJAC)[7] = 	(  jactmp * 	(  	(  r01 * r20 )
 + 	(  -1.00000000000000000e+00 * 	(  r00 * r21 )
 )
 )
 )
);
((IJAC)[2] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r02 * r11 )
 )
 + 	(  r01 * r12 )
 )
 )
);
((IJAC)[5] = 	(  jactmp * 	(  	(  r02 * r10 )
 + 	(  -1.00000000000000000e+00 * 	(  r00 * r12 )
 )
 )
 )
);
((IJAC)[8] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r01 * r10 )
 )
 + 	(  r00 * r11 )
 )
 )
);
}((L_RES)[0] = 	(  	(  (IJAC)[0] * (RES)[0] )
 + 	(  	(  (IJAC)[1] * (RES)[1] )
 + 	(  (IJAC)[2] * (RES)[2] )
 )
 )
);
((L_RES)[1] = 	(  	(  (IJAC)[3] * (RES)[0] )
 + 	(  	(  (IJAC)[4] * (RES)[1] )
 + 	(  (IJAC)[5] * (RES)[2] )
 )
 )
);
((L_RES)[2] = 	(  	(  (IJAC)[6] * (RES)[0] )
 + 	(  	(  (IJAC)[7] * (RES)[1] )
 + 	(  (IJAC)[8] * (RES)[2] )
 )
 )
);
(X2 = 	(  X2 - (L_RES)[0] )
);
(Y2 = 	(  Y2 - (L_RES)[1] )
);
(Z2 = 	(  Z2 - (L_RES)[2] )
);
}
}}((	(  local_particle_head + 	(  g * 6 )
 )
)[0] = 	(  X2 + 5.00000000000000000e-01 )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[1] = 	(  Y2 + 5.00000000000000000e-01 )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[2] = 	(  Z2 + 5.00000000000000000e-01 )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[3] = 	(  	(  X2 - xx1 )
 / Deltat )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[4] = 	(  	(  Y2 - xy1 )
 / Deltat )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[5] = 	(  	(  Z2 - xz1 )
 / Deltat )
);
{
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

	double  Jx = 	(  grid_geo_x * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * 	(  (f0_y2)[xyzy] * (f0_z2)[xyzz] )
 )
 )
 ;

((shJ1)[	(  	(  	(  	(  3 * allidx )
 + 0 )
 * IDX_LOCAL_XLEN )
 + __idx )
] = 	(  (shJ1)[	(  	(  	(  	(  3 * allidx )
 + 0 )
 * IDX_LOCAL_XLEN )
 + __idx )
] + 	(  	(  Tori_X0 / 	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 )
 * 	(  Charge0 * Jx )
 )
 )
);
	double  Jy = 	(  grid_geo_y * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * 	(  (f0_x1)[xyzx] * (f0_z2)[xyzz] )
 )
 )
 ;

((shJ1)[	(  	(  	(  	(  3 * allidx )
 + 1 )
 * IDX_LOCAL_XLEN )
 + __idx )
] = 	(  (shJ1)[	(  	(  	(  	(  3 * allidx )
 + 1 )
 * IDX_LOCAL_XLEN )
 + __idx )
] + 	(  	(  	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 / Tori_X0 )
 * 	(  Charge0 * Jy )
 )
 )
);
	double  Jz = 	(  grid_geo_z * 	(  	(  (if1_z2)[xyzz] - (if1_z1)[xyzz] )
 * 	(  (f0_x1)[xyzx] * (f0_y1)[xyzy] )
 )
 )
 ;

((shJ1)[	(  	(  	(  	(  3 * allidx )
 + 2 )
 * IDX_LOCAL_XLEN )
 + __idx )
] = 	(  (shJ1)[	(  	(  	(  	(  3 * allidx )
 + 2 )
 * IDX_LOCAL_XLEN )
 + __idx )
] + 	(  	(  Tori_X0 / 	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 )
 * 	(  Charge0 * Jz )
 )
 )
);
}
}}
}}
}}}
}{
	long  g ;

	for ((g = 0) ; 	(  g < numcp )
 ; (g = 	(  g + 1 )
))
	{
}
}{
	long  inner_step ;

	for ((inner_step = 0) ; 	(  inner_step < numcp )
 ; (inner_step = 	(  inner_step + 1 )
))
	{
{
	long  inner_g ;

	for ((inner_g = 0) ; 	(  inner_g < 6 )
 ; (inner_g = 	(  inner_g + 1 )
))
	{
((	(  	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
 + 	(  iba_tmp * 6 )
 )
)[	(  	(  inner_step * 6 )
 + inner_g )
] = (	(  local_particle_head + 	(  0 * 6 )
 )
)[	(  	(  inner_step * 6 )
 + inner_g )
]);
}
}}
}0;
}
}{
	long  lg = 0 ;

	__syncthreads (  )
;
	for (lg=0 ; 	(  	(  lg + __idx )
 < 375 )
 ; (lg = 	(  lg + __xlen )
))
	{
	double  inctmp = 0 ;

{
	long  i ;

	for ((i = 0) ; 	(  i < IDX_LOCAL_XLEN )
 ; (i = 	(  i + 1 )
))
	{
(inctmp = 	(  inctmp + (shJ1)[	(  	(  	(  lg + __idx )
 * IDX_LOCAL_XLEN )
 + i )
] )
);
}
}((shJ0)[	(  lg + __idx )
] = 	(  (shJ0)[	(  lg + __idx )
] + inctmp )
);
}
	__syncthreads (  )
;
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
			double  DELTAT = Deltat ;

	double  grid_geo_x = 	(  DELTA_X / 	(  DELTA_Y * DELTA_Z )
 )
 ;

	double  grid_geo_y = 	(  DELTA_Y / 	(  DELTA_Z * DELTA_X )
 )
 ;

	double  grid_geo_z = 	(  DELTA_Z / 	(  DELTA_X * DELTA_Y )
 )
 ;

	double  XO = (xoffset)[__idy] ;

	int  Midx = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[0] )
):(mdx)) ;

	int  Midy = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
)[1] )
):(mdy)) ;

	int  Midz = ((use_local_particle_position)?(	floor ( (	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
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

	int  Bidx = 	(  Midx - 2 )
 ;

	int  Bidy = 	(  Midy - 2 )
 ;

	int  Bidz = 	(  Midz - 2 )
 ;

	double  Mass = 1.00000000000000000e+00 ;

	double  Charge = 	(  Charge0 / Mass0 )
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
	long  MYGEN267 = 0 ;

	for (0 ; 	(  MYGEN267 < 	(  3 * 5 )
 )
 ; (MYGEN267 = 	(  MYGEN267 + __xlen )
))
	{
	int  ridx = 	(  MYGEN267 + __idx )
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
	long  MYGEN269 = 0 ;

	for (0 ; 	(  MYGEN269 < 	(  3 * 5 )
 )
 ; (MYGEN269 = 	(  MYGEN269 + __xlen )
))
	{
	int  ridx = 	(  MYGEN269 + __idx )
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
	long  MYGEN271 = 0 ;

	for (0 ; 	(  MYGEN271 < 	(  3 * 5 )
 )
 ; (MYGEN271 = 	(  MYGEN271 + __xlen )
))
	{
	int  ridx = 	(  MYGEN271 + __idx )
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
	long  MYGEN273 = 0 ;

	for (0 ; 	(  MYGEN273 < 	(  3 * 5 )
 )
 ; (MYGEN273 = 	(  MYGEN273 + __xlen )
))
	{
	int  ridx = 	(  MYGEN273 + __idx )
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
	long  lg ;

	for ((lg = 0) ; 	(  lg < 375 )
 ; (lg = 	(  lg + 1 )
))
	{
((shJ1)[	(  	(  lg * IDX_LOCAL_XLEN )
 + __idx )
] = 0);
}
}	__syncthreads (  )
;
	__syncthreads (  )
;
{
	long  gMYGEN275 = 0 ;

	for (0 ; 	(  	(  gMYGEN275 + 	(  __idx * 1 )
 )
 < load0 )
 ; (gMYGEN275 = 	(  gMYGEN275 + 	(  1 * __xlen )
 )
))
	{
	long  iba_tmp = 	(  	(  __idx * 1 )
 + gMYGEN275 )
 ;

	long  numcp = 1 ;

	double   local_particle_head  [	(  1 * 6 )
];
{
{
	long  inner_step ;

	for ((inner_step = 0) ; 	(  inner_step < numcp )
 ; (inner_step = 	(  inner_step + 1 )
))
	{
{
	long  inner_g ;

	for ((inner_g = 0) ; 	(  inner_g < 6 )
 ; (inner_g = 	(  inner_g + 1 )
))
	{
((	(  local_particle_head + 	(  0 * 6 )
 )
)[	(  	(  inner_step * 6 )
 + inner_g )
] = (	(  	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
 + 	(  iba_tmp * 6 )
 )
)[	(  	(  inner_step * 6 )
 + inner_g )
]);
}
}}
}}	double   a_f  [	(  1 * 3 )
];
0;
{
	long  g ;

	for ((g = 0) ; 	(  g < numcp )
 ; (g = 	(  g + 1 )
))
	{
	double  vx0 = (	(  local_particle_head + 	(  g * 6 )
 )
)[3] ;

	double  vy0 = (	(  local_particle_head + 	(  g * 6 )
 )
)[4] ;

	double  vz0 = (	(  local_particle_head + 	(  g * 6 )
 )
)[5] ;

	double  xx1 = 	(  (	(  local_particle_head + 	(  g * 6 )
 )
)[0] - 5.00000000000000000e-01 )
 ;

	double  xy1 = 	(  (	(  local_particle_head + 	(  g * 6 )
 )
)[1] - 5.00000000000000000e-01 )
 ;

	double  xz1 = 	(  (	(  local_particle_head + 	(  g * 6 )
 )
)[2] - 5.00000000000000000e-01 )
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

	double  Midy0 = 	floor ( xy0 )
 ;

	double  Midz0 = 	floor ( xz0 )
 ;

	double  Midx1 = 	floor ( xx1 )
 ;

	double  Midy1 = 	floor ( xy1 )
 ;

	double  Midz1 = 	floor ( xz1 )
 ;

	double  rx0 = 	(  xx0 - Midx0 )
 ;

	double  ry0 = 	(  xy0 - Midy0 )
 ;

	double  rz0 = 	(  xz0 - Midz0 )
 ;

	double  rx1 = 	(  xx1 - Midx1 )
 ;

	double  ry1 = 	(  xy1 - Midy1 )
 ;

	double  rz1 = 	(  xz1 - Midz1 )
 ;

	double  X0 = xx0 ;

	double  X1 = xx1 ;

	double  Y0 = xy0 ;

	double  Y1 = xy1 ;

	double  Z0 = xz0 ;

	double  Z1 = xz1 ;

	double   f0_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x0)[i] = 0);
}
}	double   f1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x0)[i] = 0);
}
}	double   if1_x0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_x0)[i] = 0);
}
}	double   f0_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y0)[i] = 0);
}
}	double   f1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y0)[i] = 0);
}
}	double   if1_y0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_y0)[i] = 0);
}
}	double   f0_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z0)[i] = 0);
}
}	double   f1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z0)[i] = 0);
}
}	double   if1_z0  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_z0)[i] = 0);
}
}	double   f0_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x1)[i] = 0);
}
}	double   f1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x1)[i] = 0);
}
}	double   if1_x1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_x1)[i] = 0);
}
}	double   f0_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y1)[i] = 0);
}
}	double   f1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y1)[i] = 0);
}
}	double   if1_y1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_y1)[i] = 0);
}
}	double   f0_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z1)[i] = 0);
}
}	double   f1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z1)[i] = 0);
}
}	double   if1_z1  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_z1)[i] = 0);
}
}	int  ixx0 = ((	(  xx0 >= Midx )
)?(1):(0)) ;

	int  ixy0 = ((	(  xy0 >= Midy )
)?(1):(0)) ;

	int  ixz0 = ((	(  xz0 >= Midz )
)?(1):(0)) ;

	int  ixx1 = ((	(  xx1 >= Midx )
)?(1):(0)) ;

	int  ixy1 = ((	(  xy1 >= Midy )
)?(1):(0)) ;

	int  ixz1 = ((	(  xz1 >= Midz )
)?(1):(0)) ;

((if1_x0)[0] = 1);
((if1_x0)[1] = 1);
((if1_y0)[0] = 1);
((if1_y0)[1] = 1);
((if1_z0)[0] = 1);
((if1_z0)[1] = 1);
((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((f0_x0)[	(  0 + ixx0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_x0)[	(  0 + ixx0 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
);
((if1_x0)[	(  0 + ixx0 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_x0)[	(  1 + ixx0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_x0)[	(  1 + ixx0 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
 )
);
((if1_x0)[	(  1 + ixx0 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_x0)[	(  2 + ixx0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_x0)[	(  2 + ixx0 )
] = 	(  5.00000000000000000e-01 * rx0 )
);
((if1_x0)[	(  2 + ixx0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x0)[	(  3 + ixx0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[	(  0 + ixy0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_y0)[	(  0 + ixy0 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
);
((if1_y0)[	(  0 + ixy0 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_y0)[	(  1 + ixy0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_y0)[	(  1 + ixy0 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
 )
);
((if1_y0)[	(  1 + ixy0 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_y0)[	(  2 + ixy0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_y0)[	(  2 + ixy0 )
] = 	(  5.00000000000000000e-01 * ry0 )
);
((if1_y0)[	(  2 + ixy0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y0)[	(  3 + ixy0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[	(  0 + ixz0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_z0)[	(  0 + ixz0 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
);
((if1_z0)[	(  0 + ixz0 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_z0)[	(  1 + ixz0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_z0)[	(  1 + ixz0 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
 )
);
((if1_z0)[	(  1 + ixz0 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_z0)[	(  2 + ixz0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_z0)[	(  2 + ixz0 )
] = 	(  5.00000000000000000e-01 * rz0 )
);
((if1_z0)[	(  2 + ixz0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z0)[	(  3 + ixz0 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz0 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[	(  0 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_x1)[	(  0 + ixx1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((if1_x1)[	(  0 + ixx1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_x1)[	(  1 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_x1)[	(  1 + ixx1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((if1_x1)[	(  1 + ixx1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_x1)[	(  2 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_x1)[	(  2 + ixx1 )
] = 	(  5.00000000000000000e-01 * rx1 )
);
((if1_x1)[	(  2 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[	(  3 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[	(  0 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_y1)[	(  0 + ixy1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((if1_y1)[	(  0 + ixy1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_y1)[	(  1 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_y1)[	(  1 + ixy1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((if1_y1)[	(  1 + ixy1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_y1)[	(  2 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_y1)[	(  2 + ixy1 )
] = 	(  5.00000000000000000e-01 * ry1 )
);
((if1_y1)[	(  2 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[	(  3 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[	(  0 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_z1)[	(  0 + ixz1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((if1_z1)[	(  0 + ixz1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_z1)[	(  1 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_z1)[	(  1 + ixz1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((if1_z1)[	(  1 + ixz1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_z1)[	(  2 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_z1)[	(  2 + ixz1 )
] = 	(  5.00000000000000000e-01 * rz1 )
);
((if1_z1)[	(  2 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[	(  3 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  Ex1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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
 + 0 )
] * 	(  (f1_x1)[xyzx] * 	(  (f0_y1)[xyzy] * (f0_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}(Ex1 = sum0);
}	double  Ey1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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
 + 1 )
] * 	(  (f1_y1)[xyzy] * 	(  (f0_x1)[xyzx] * (f0_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}(Ey1 = sum0);
}	double  Ez1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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
 + 2 )
] * 	(  (f1_z1)[xyzz] * 	(  (f0_x1)[xyzx] * (f0_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}(Ez1 = sum0);
}	double  res_0 ;

	double  res_1 ;

	double  res_2 ;

(res_0 = 	(  	(  Charge * Ex1 )
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  -2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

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
);
{
	double  B0z_intxX0Y1Z1X1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB0)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z1)[xyzz] * 	(  	(  (if1_x1)[xyzx] - (if1_x0)[xyzx] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}(B0z_intxX0Y1Z1X1 = sum0);
}(res_1 = 	(  	(  Charge * Ey1 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * B0z_intxX0Y1Z1X1 )
 )
 )
 + 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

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
 )
 )
 )
);
}{
	double  B0y_intxX0Y1Z1X1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB0)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_x1)[xyzx] - (if1_x0)[xyzx] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}(B0y_intxX0Y1Z1X1 = sum0);
}	double  B0x_intyX0Y0Z1Y1 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB0)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x0)[xyzx] * 	(  	(  (if1_y1)[xyzy] - (if1_y0)[xyzy] )
 * (f1_z1)[xyzz] )
 )
 )
 )
);
}
}}
}}
}(B0x_intyX0Y0Z1Y1 = sum0);
}(res_2 = 	(  	(  Charge * Ez1 )
 + 	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * B0x_intyX0Y0Z1Y1 )
 + B0y_intxX0Y1Z1X1 )
 )
 )
 + 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 ;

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
 )
 )
);
}	double  X2 = 	(  	(  2 * xx1 )
 - xx0 )
 ;

	double  Y2 = 	(  	(  2 * xy1 )
 - xy0 )
 ;

	double  Z2 = 	(  	(  2 * xz1 )
 - xz0 )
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
}	double   f1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x2)[i] = 0);
}
}	double   if1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_x2)[i] = 0);
}
}	double   df0_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_x2)[i] = 0);
}
}	double   dif1_x2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_x2)[i] = 0);
}
}	double   f0_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y2)[i] = 0);
}
}	double   f1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y2)[i] = 0);
}
}	double   if1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_y2)[i] = 0);
}
}	double   df0_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_y2)[i] = 0);
}
}	double   dif1_y2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_y2)[i] = 0);
}
}	double   f0_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z2)[i] = 0);
}
}	double   f1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z2)[i] = 0);
}
}	double   if1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_z2)[i] = 0);
}
}	double   df0_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_z2)[i] = 0);
}
}	double   dif1_z2  [5];
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_z2)[i] = 0);
}
}{
	int  ixx0 = ((	(  xx0 >= Midx )
)?(1):(0)) ;

	int  ixy0 = ((	(  xy0 >= Midy )
)?(1):(0)) ;

	int  ixz0 = ((	(  xz0 >= Midz )
)?(1):(0)) ;

	int  ixx1 = ((	(  xx1 >= Midx )
)?(1):(0)) ;

	int  ixy1 = ((	(  xy1 >= Midy )
)?(1):(0)) ;

	int  ixz1 = ((	(  xz1 >= Midz )
)?(1):(0)) ;

}((if1_x1)[0] = 1);
((if1_x1)[1] = 1);
((if1_y1)[0] = 1);
((if1_y1)[1] = 1);
((if1_z1)[0] = 1);
((if1_z1)[1] = 1);
((f0_x1)[	(  0 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_x1)[	(  0 + ixx1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((if1_x1)[	(  0 + ixx1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_x1)[	(  1 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_x1)[	(  1 + ixx1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
 )
);
((if1_x1)[	(  1 + ixx1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_x1)[	(  2 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_x1)[	(  2 + ixx1 )
] = 	(  5.00000000000000000e-01 * rx1 )
);
((if1_x1)[	(  2 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_x1)[	(  3 + ixx1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[	(  0 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_y1)[	(  0 + ixy1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((if1_y1)[	(  0 + ixy1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_y1)[	(  1 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_y1)[	(  1 + ixy1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
 )
);
((if1_y1)[	(  1 + ixy1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_y1)[	(  2 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_y1)[	(  2 + ixy1 )
] = 	(  5.00000000000000000e-01 * ry1 )
);
((if1_y1)[	(  2 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_y1)[	(  3 + ixy1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[	(  0 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f1_z1)[	(  0 + ixz1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((if1_z1)[	(  0 + ixz1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
((f0_z1)[	(  1 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
((f1_z1)[	(  1 + ixz1 )
] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
 )
);
((if1_z1)[	(  1 + ixz1 )
] = 	(  	(  2.50000000000000000e-01 * ({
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
((f0_z1)[	(  2 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
((f1_z1)[	(  2 + ixz1 )
] = 	(  5.00000000000000000e-01 * rz1 )
);
((if1_z1)[	(  2 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
((f0_z1)[	(  3 + ixz1 )
] = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz1 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
{
	double  maxerr = 0.00000000000000000e+00 ;

	double  RPL00 ;

	double  RPL10 ;

	double  RPL20 ;

	double   RES  [3];
	double   L_RES  [3];
	double   JAC  [9];
	double   IJAC  [9];
	double  simd_zero = 0.00000000000000000e+00 ;

{
	long  z ;

	for ((z = 0) ; 	(  z < 32 )
 ; (z = 	(  z + 1 )
))
	{
{
	double  xx2 = X2 ;

	double  xy2 = Y2 ;

	double  xz2 = Z2 ;

	double  Midx2 = 	floor ( xx2 )
 ;

	double  Midy2 = 	floor ( xy2 )
 ;

	double  Midz2 = 	floor ( xz2 )
 ;

	double  rx2 = 	(  xx2 - Midx2 )
 ;

	double  ry2 = 	(  xy2 - Midy2 )
 ;

	double  rz2 = 	(  xz2 - Midz2 )
 ;

(RPL00 = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
);
(RPL10 = 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
(RPL20 = 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * RPL10 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 ;

1;
}) * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * RPL10 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 )
);
{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_x2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_y2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f0_z2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((f1_z2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((if1_z2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((df0_z2)[i] = 0);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((dif1_z2)[i] = 0);
}
}((if1_x2)[0] = 1);
((if1_x2)[1] = 1);
((if1_y2)[0] = 1);
((if1_y2)[1] = 1);
((if1_z2)[0] = 1);
((if1_z2)[1] = 1);
	double  ixx2 = 	(  xx2 >= Midx )
 ;

	double  ixy2 = 	(  xy2 >= Midy )
 ;

	double  ixz2 = 	(  xz2 >= Midz )
 ;

	double  f0_0x2_nv_bac ;

(f0_0x2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_0x2_nv_bac ;

(df0_0x2_nv_bac = 	(  -5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
	double  dif1_0x2_nv_bac ;

(dif1_0x2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
	double  f1_0x2_nv_bac ;

(f1_0x2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
);
	double  if1_0x2_nv_bac ;

(if1_0x2_nv_bac = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
	double  f0_1x2_nv_bac ;

(f0_1x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
	double  df0_1x2_nv_bac ;

(df0_1x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
);
	double  dif1_1x2_nv_bac ;

(dif1_1x2_nv_bac = 	(  	(  5.00000000000000000e-01 * rx2 )
 + 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * rx2 )
 )
 )
 )
);
	double  f1_1x2_nv_bac ;

(f1_1x2_nv_bac = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 )
 )
);
	double  if1_1x2_nv_bac ;

(if1_1x2_nv_bac = 	(  	(  2.50000000000000000e-01 * ({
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
	double  f0_2x2_nv_bac ;

(f0_2x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
	double  df0_2x2_nv_bac ;

(df0_2x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * rx2 )
 )
 )
);
	double  dif1_2x2_nv_bac ;

(dif1_2x2_nv_bac = 	(  5.00000000000000000e-01 * rx2 )
);
	double  f1_2x2_nv_bac ;

(f1_2x2_nv_bac = 	(  5.00000000000000000e-01 * rx2 )
);
	double  if1_2x2_nv_bac ;

(if1_2x2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  f0_3x2_nv_bac ;

(f0_3x2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rx2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_3x2_nv_bac ;

(df0_3x2_nv_bac = 	(  5.00000000000000000e-01 * rx2 )
);
	double  f0_0y2_nv_bac ;

(f0_0y2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_0y2_nv_bac ;

(df0_0y2_nv_bac = 	(  -5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
	double  dif1_0y2_nv_bac ;

(dif1_0y2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
	double  f1_0y2_nv_bac ;

(f1_0y2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
);
	double  if1_0y2_nv_bac ;

(if1_0y2_nv_bac = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
	double  f0_1y2_nv_bac ;

(f0_1y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
	double  df0_1y2_nv_bac ;

(df0_1y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
);
	double  dif1_1y2_nv_bac ;

(dif1_1y2_nv_bac = 	(  	(  5.00000000000000000e-01 * ry2 )
 + 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * ry2 )
 )
 )
 )
);
	double  f1_1y2_nv_bac ;

(f1_1y2_nv_bac = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 )
 )
);
	double  if1_1y2_nv_bac ;

(if1_1y2_nv_bac = 	(  	(  2.50000000000000000e-01 * ({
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
	double  f0_2y2_nv_bac ;

(f0_2y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
	double  df0_2y2_nv_bac ;

(df0_2y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * ry2 )
 )
 )
);
	double  dif1_2y2_nv_bac ;

(dif1_2y2_nv_bac = 	(  5.00000000000000000e-01 * ry2 )
);
	double  f1_2y2_nv_bac ;

(f1_2y2_nv_bac = 	(  5.00000000000000000e-01 * ry2 )
);
	double  if1_2y2_nv_bac ;

(if1_2y2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  f0_3y2_nv_bac ;

(f0_3y2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = ry2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_3y2_nv_bac ;

(df0_3y2_nv_bac = 	(  5.00000000000000000e-01 * ry2 )
);
	double  f0_0z2_nv_bac ;

(f0_0z2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_0z2_nv_bac ;

(df0_0z2_nv_bac = 	(  -5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
	double  dif1_0z2_nv_bac ;

(dif1_0z2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
	double  f1_0z2_nv_bac ;

(f1_0z2_nv_bac = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
);
	double  if1_0z2_nv_bac ;

(if1_0z2_nv_bac = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
);
	double  f0_1z2_nv_bac ;

(f0_1z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  ({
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
	double  df0_1z2_nv_bac ;

(df0_1z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
);
	double  dif1_1z2_nv_bac ;

(dif1_1z2_nv_bac = 	(  	(  5.00000000000000000e-01 * rz2 )
 + 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * rz2 )
 )
 )
 )
);
	double  f1_1z2_nv_bac ;

(f1_1z2_nv_bac = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 )
 )
);
	double  if1_1z2_nv_bac ;

(if1_1z2_nv_bac = 	(  	(  2.50000000000000000e-01 * ({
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
	double  f0_2z2_nv_bac ;

(f0_2z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
);
	double  df0_2z2_nv_bac ;

(df0_2z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * rz2 )
 )
 )
);
	double  dif1_2z2_nv_bac ;

(dif1_2z2_nv_bac = 	(  5.00000000000000000e-01 * rz2 )
);
	double  f1_2z2_nv_bac ;

(f1_2z2_nv_bac = 	(  5.00000000000000000e-01 * rz2 )
);
	double  if1_2z2_nv_bac ;

(if1_2z2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  f0_3z2_nv_bac ;

(f0_3z2_nv_bac = 	(  2.50000000000000000e-01 * ({
	double  tmppowvar = rz2 ;

	(  tmppowvar * tmppowvar )
;
}) )
);
	double  df0_3z2_nv_bac ;

(df0_3z2_nv_bac = 	(  5.00000000000000000e-01 * rz2 )
);
((f0_x2)[0] = 	(  	(  ixx2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f0_0x2_nv_bac )
 )
);
((df0_x2)[0] = 	(  	(  ixx2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * df0_0x2_nv_bac )
 )
);
((dif1_x2)[0] = 	(  	(  ixx2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * dif1_0x2_nv_bac )
 )
);
((f1_x2)[0] = 	(  	(  ixx2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f1_0x2_nv_bac )
 )
);
((if1_x2)[0] = 	(  	(  ixx2 * 1.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * if1_0x2_nv_bac )
 )
);
((f0_x2)[1] = 	(  	(  ixx2 * f0_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f0_1x2_nv_bac )
 )
);
((df0_x2)[1] = 	(  	(  ixx2 * df0_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * df0_1x2_nv_bac )
 )
);
((dif1_x2)[1] = 	(  	(  ixx2 * dif1_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * dif1_1x2_nv_bac )
 )
);
((f1_x2)[1] = 	(  	(  ixx2 * f1_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f1_1x2_nv_bac )
 )
);
((if1_x2)[1] = 	(  	(  ixx2 * if1_0x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * if1_1x2_nv_bac )
 )
);
((f0_x2)[2] = 	(  	(  ixx2 * f0_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f0_2x2_nv_bac )
 )
);
((df0_x2)[2] = 	(  	(  ixx2 * df0_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * df0_2x2_nv_bac )
 )
);
((dif1_x2)[2] = 	(  	(  ixx2 * dif1_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * dif1_2x2_nv_bac )
 )
);
((f1_x2)[2] = 	(  	(  ixx2 * f1_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f1_2x2_nv_bac )
 )
);
((if1_x2)[2] = 	(  	(  ixx2 * if1_1x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * if1_2x2_nv_bac )
 )
);
((f0_x2)[3] = 	(  	(  ixx2 * f0_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * f0_3x2_nv_bac )
 )
);
((df0_x2)[3] = 	(  	(  ixx2 * df0_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * df0_3x2_nv_bac )
 )
);
((dif1_x2)[3] = 	(  	(  ixx2 * dif1_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((f1_x2)[3] = 	(  	(  ixx2 * f1_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((if1_x2)[3] = 	(  	(  ixx2 * if1_2x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((f0_x2)[4] = 	(  	(  ixx2 * f0_3x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((df0_x2)[4] = 	(  	(  ixx2 * df0_3x2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixx2 )
 * 0 )
 )
);
((f0_y2)[0] = 	(  	(  ixy2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f0_0y2_nv_bac )
 )
);
((df0_y2)[0] = 	(  	(  ixy2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * df0_0y2_nv_bac )
 )
);
((dif1_y2)[0] = 	(  	(  ixy2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * dif1_0y2_nv_bac )
 )
);
((f1_y2)[0] = 	(  	(  ixy2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f1_0y2_nv_bac )
 )
);
((if1_y2)[0] = 	(  	(  ixy2 * 1.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * if1_0y2_nv_bac )
 )
);
((f0_y2)[1] = 	(  	(  ixy2 * f0_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f0_1y2_nv_bac )
 )
);
((df0_y2)[1] = 	(  	(  ixy2 * df0_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * df0_1y2_nv_bac )
 )
);
((dif1_y2)[1] = 	(  	(  ixy2 * dif1_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * dif1_1y2_nv_bac )
 )
);
((f1_y2)[1] = 	(  	(  ixy2 * f1_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f1_1y2_nv_bac )
 )
);
((if1_y2)[1] = 	(  	(  ixy2 * if1_0y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * if1_1y2_nv_bac )
 )
);
((f0_y2)[2] = 	(  	(  ixy2 * f0_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f0_2y2_nv_bac )
 )
);
((df0_y2)[2] = 	(  	(  ixy2 * df0_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * df0_2y2_nv_bac )
 )
);
((dif1_y2)[2] = 	(  	(  ixy2 * dif1_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * dif1_2y2_nv_bac )
 )
);
((f1_y2)[2] = 	(  	(  ixy2 * f1_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f1_2y2_nv_bac )
 )
);
((if1_y2)[2] = 	(  	(  ixy2 * if1_1y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * if1_2y2_nv_bac )
 )
);
((f0_y2)[3] = 	(  	(  ixy2 * f0_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * f0_3y2_nv_bac )
 )
);
((df0_y2)[3] = 	(  	(  ixy2 * df0_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * df0_3y2_nv_bac )
 )
);
((dif1_y2)[3] = 	(  	(  ixy2 * dif1_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((f1_y2)[3] = 	(  	(  ixy2 * f1_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((if1_y2)[3] = 	(  	(  ixy2 * if1_2y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((f0_y2)[4] = 	(  	(  ixy2 * f0_3y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((df0_y2)[4] = 	(  	(  ixy2 * df0_3y2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixy2 )
 * 0 )
 )
);
((f0_z2)[0] = 	(  	(  ixz2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f0_0z2_nv_bac )
 )
);
((df0_z2)[0] = 	(  	(  ixz2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * df0_0z2_nv_bac )
 )
);
((dif1_z2)[0] = 	(  	(  ixz2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * dif1_0z2_nv_bac )
 )
);
((f1_z2)[0] = 	(  	(  ixz2 * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f1_0z2_nv_bac )
 )
);
((if1_z2)[0] = 	(  	(  ixz2 * 1.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * if1_0z2_nv_bac )
 )
);
((f0_z2)[1] = 	(  	(  ixz2 * f0_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f0_1z2_nv_bac )
 )
);
((df0_z2)[1] = 	(  	(  ixz2 * df0_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * df0_1z2_nv_bac )
 )
);
((dif1_z2)[1] = 	(  	(  ixz2 * dif1_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * dif1_1z2_nv_bac )
 )
);
((f1_z2)[1] = 	(  	(  ixz2 * f1_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f1_1z2_nv_bac )
 )
);
((if1_z2)[1] = 	(  	(  ixz2 * if1_0z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * if1_1z2_nv_bac )
 )
);
((f0_z2)[2] = 	(  	(  ixz2 * f0_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f0_2z2_nv_bac )
 )
);
((df0_z2)[2] = 	(  	(  ixz2 * df0_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * df0_2z2_nv_bac )
 )
);
((dif1_z2)[2] = 	(  	(  ixz2 * dif1_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * dif1_2z2_nv_bac )
 )
);
((f1_z2)[2] = 	(  	(  ixz2 * f1_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f1_2z2_nv_bac )
 )
);
((if1_z2)[2] = 	(  	(  ixz2 * if1_1z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * if1_2z2_nv_bac )
 )
);
((f0_z2)[3] = 	(  	(  ixz2 * f0_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * f0_3z2_nv_bac )
 )
);
((df0_z2)[3] = 	(  	(  ixz2 * df0_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * df0_3z2_nv_bac )
 )
);
((dif1_z2)[3] = 	(  	(  ixz2 * dif1_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
((f1_z2)[3] = 	(  	(  ixz2 * f1_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
((if1_z2)[3] = 	(  	(  ixz2 * if1_2z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
((f0_z2)[4] = 	(  	(  ixz2 * f0_3z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
((df0_z2)[4] = 	(  	(  ixz2 * df0_3z2_nv_bac )
 + 	(  	(  1.00000000000000000e+00 - ixz2 )
 * 0 )
 )
);
}{
	double  B1z_intyX1Y1Z2Y2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z2)[xyzz] * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}(B1z_intyX1Y1Z2Y2 = sum0);
}	double  B1y_intzX1Y1Z1Z2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  	(  (if1_z2)[xyzz] - (if1_z1)[xyzz] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}(B1y_intzX1Y1Z1Z2 = sum0);
}((RES)[0] = 	(  	(  	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * B1y_intzX1Y1Z1Z2 )
 + B1z_intyX1Y1Z2Y2 )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 + res_0 )
 + simd_zero )
);
}{
	double  B1x_intzX1Y1Z1Z2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x1)[xyzx] * 	(  	(  (if1_z2)[xyzz] - (if1_z1)[xyzz] )
 * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}(B1x_intzX1Y1Z1Z2 = sum0);
}((RES)[1] = 	(  	(  	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * B1x_intzX1Y1Z1Z2 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 + res_1 )
 + simd_zero )
);
}((RES)[2] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 + res_2 )
 + simd_zero )
);
(maxerr = 0);
{
	long  i ;

	for ((i = 0) ; 	(  i < 3 )
 ; (i = 	(  i + 1 )
))
	{
	double  absvalv = 	fabs ( (RES)[i] )
 ;

	double  absval = absvalv ;

(maxerr = ((	(  absval > maxerr )
)?(absval):(maxerr)));
}
}	if (  	(  maxerr < Solve_Err )
  ){  
		break;

	}else{
		0;

	 }

((JAC)[0] = 	(  	(  	(  2.50000000000000000e-01 * 	(  Mass * 	(  	(  	(  -2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 + simd_zero )
);
((JAC)[1] = 	(  	(  	(  5.00000000000000000e-01 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  -2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 )
 + simd_zero )
);
((JAC)[2] = 	(  	(  5.00000000000000000e-01 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  	(  -2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 + simd_zero )
);
{
	double  B1z_inty_yX1Y1Z2Y2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (f0_z2)[xyzz] * 	(  (dif1_y2)[xyzy] * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}(B1z_inty_yX1Y1Z2Y2 = sum0);
}((JAC)[3] = 	(  	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * B1z_inty_yX1Y1Z2Y2 )
 )
 + 	(  	(  -5.00000000000000000e-01 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 + 	(  1.00000000000000000e+00 * 	(  Mass * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 )
 )
 + simd_zero )
);
}((JAC)[4] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 + simd_zero )
);
((JAC)[5] = 	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 )
 + simd_zero )
);
{
	double  B1z_inty_zX1Y1Z2Y2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (df0_z2)[xyzz] * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}(B1z_inty_zX1Y1Z2Y2 = sum0);
}	double  B1y_intz_zX1Y1Z1Z2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (f0_y1)[xyzy] * 	(  (dif1_z2)[xyzz] * (f1_x1)[xyzx] )
 )
 )
 )
);
}
}}
}}
}(B1y_intz_zX1Y1Z1Z2 = sum0);
}((JAC)[6] = 	(  	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * 	(  	(  -1.00000000000000000e+00 * B1y_intz_zX1Y1Z1Z2 )
 + B1z_inty_zX1Y1Z2Y2 )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = Tori_X0 ;

tmppowvar;
}) )
 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  RPL00 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 + simd_zero )
);
}{
	double  B1x_intz_zX1Y1Z1Z2 ;

{
	double  sum0 = 0.00000000000000000e+00 ;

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

(sum0 = 	(  sum0 + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (f0_x1)[xyzx] * 	(  (dif1_z2)[xyzz] * (f1_y1)[xyzy] )
 )
 )
 )
);
}
}}
}}
}(B1x_intz_zX1Y1Z1Z2 = sum0);
}((JAC)[7] = 	(  	(  	(  Charge * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

tmppowvar;
}) )
 * B1x_intz_zX1Y1Z1Z2 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 )
 )
 )
 )
 + simd_zero )
);
}((JAC)[8] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * 	(  tmppowvar * 	(  tmppowvar * tmppowvar )
 )
 )
;
}) )
 * 	(  ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 )
 )
 ;

tmppowvar;
}) )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_X ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Y ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * 	(  ({
	double  tmppowvar = RPL00 ;

	(  tmppowvar * tmppowvar )
;
}) * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 ;

	(  tmppowvar * tmppowvar )
;
}) )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	double  tmppowvar = DELTA_Z ;

	(  tmppowvar * tmppowvar )
;
}) * 	(  	(  1.00000000000000000e+00 / ({
	double  tmppowvar = DELTAT ;

	(  tmppowvar * tmppowvar )
;
}) )
 * ({
	double  tmppowvar = 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 ;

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
 )
 + simd_zero )
);
{
	double  r00 = (JAC)[0] ;

	double  r10 = (JAC)[3] ;

	double  r20 = (JAC)[6] ;

	double  r01 = (JAC)[1] ;

	double  r11 = (JAC)[4] ;

	double  r21 = (JAC)[7] ;

	double  r02 = (JAC)[2] ;

	double  r12 = (JAC)[5] ;

	double  r22 = (JAC)[8] ;

	double  jactmp = 	(  1 / 	(  	(  r02 * 	(  	(  -1.00000000000000000e+00 * 	(  r11 * r20 )
 )
 + 	(  r10 * r21 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  r01 * 	(  	(  -1.00000000000000000e+00 * 	(  r12 * r20 )
 )
 + 	(  r10 * r22 )
 )
 )
 )
 + 	(  r00 * 	(  	(  -1.00000000000000000e+00 * 	(  r12 * r21 )
 )
 + 	(  r11 * r22 )
 )
 )
 )
 )
 )
 ;

((IJAC)[0] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r12 * r21 )
 )
 + 	(  r11 * r22 )
 )
 )
);
((IJAC)[3] = 	(  jactmp * 	(  	(  r12 * r20 )
 + 	(  -1.00000000000000000e+00 * 	(  r10 * r22 )
 )
 )
 )
);
((IJAC)[6] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r11 * r20 )
 )
 + 	(  r10 * r21 )
 )
 )
);
((IJAC)[1] = 	(  jactmp * 	(  	(  r02 * r21 )
 + 	(  -1.00000000000000000e+00 * 	(  r01 * r22 )
 )
 )
 )
);
((IJAC)[4] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r02 * r20 )
 )
 + 	(  r00 * r22 )
 )
 )
);
((IJAC)[7] = 	(  jactmp * 	(  	(  r01 * r20 )
 + 	(  -1.00000000000000000e+00 * 	(  r00 * r21 )
 )
 )
 )
);
((IJAC)[2] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r02 * r11 )
 )
 + 	(  r01 * r12 )
 )
 )
);
((IJAC)[5] = 	(  jactmp * 	(  	(  r02 * r10 )
 + 	(  -1.00000000000000000e+00 * 	(  r00 * r12 )
 )
 )
 )
);
((IJAC)[8] = 	(  jactmp * 	(  	(  -1.00000000000000000e+00 * 	(  r01 * r10 )
 )
 + 	(  r00 * r11 )
 )
 )
);
}((L_RES)[0] = 	(  	(  (IJAC)[0] * (RES)[0] )
 + 	(  	(  (IJAC)[1] * (RES)[1] )
 + 	(  (IJAC)[2] * (RES)[2] )
 )
 )
);
((L_RES)[1] = 	(  	(  (IJAC)[3] * (RES)[0] )
 + 	(  	(  (IJAC)[4] * (RES)[1] )
 + 	(  (IJAC)[5] * (RES)[2] )
 )
 )
);
((L_RES)[2] = 	(  	(  (IJAC)[6] * (RES)[0] )
 + 	(  	(  (IJAC)[7] * (RES)[1] )
 + 	(  (IJAC)[8] * (RES)[2] )
 )
 )
);
(X2 = 	(  X2 - (L_RES)[0] )
);
(Y2 = 	(  Y2 - (L_RES)[1] )
);
(Z2 = 	(  Z2 - (L_RES)[2] )
);
}
}}((	(  local_particle_head + 	(  g * 6 )
 )
)[0] = 	(  X2 + 5.00000000000000000e-01 )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[1] = 	(  Y2 + 5.00000000000000000e-01 )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[2] = 	(  Z2 + 5.00000000000000000e-01 )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[3] = 	(  	(  X2 - xx1 )
 / Deltat )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[4] = 	(  	(  Y2 - xy1 )
 / Deltat )
);
((	(  local_particle_head + 	(  g * 6 )
 )
)[5] = 	(  	(  Z2 - xz1 )
 / Deltat )
);
{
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

	double  Jx = 	(  grid_geo_x * 	(  	(  (if1_x2)[xyzx] - (if1_x1)[xyzx] )
 * 	(  (f0_y2)[xyzy] * (f0_z2)[xyzz] )
 )
 )
 ;

((shJ1)[	(  	(  	(  	(  3 * allidx )
 + 0 )
 * IDX_LOCAL_XLEN )
 + __idx )
] = 	(  (shJ1)[	(  	(  	(  	(  3 * allidx )
 + 0 )
 * IDX_LOCAL_XLEN )
 + __idx )
] + 	(  	(  Tori_X0 / 	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 )
 * 	(  Charge0 * Jx )
 )
 )
);
	double  Jy = 	(  grid_geo_y * 	(  	(  (if1_y2)[xyzy] - (if1_y1)[xyzy] )
 * 	(  (f0_x1)[xyzx] * (f0_z2)[xyzz] )
 )
 )
 ;

((shJ1)[	(  	(  	(  	(  3 * allidx )
 + 1 )
 * IDX_LOCAL_XLEN )
 + __idx )
] = 	(  (shJ1)[	(  	(  	(  	(  3 * allidx )
 + 1 )
 * IDX_LOCAL_XLEN )
 + __idx )
] + 	(  	(  	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 / Tori_X0 )
 * 	(  Charge0 * Jy )
 )
 )
);
	double  Jz = 	(  grid_geo_z * 	(  	(  (if1_z2)[xyzz] - (if1_z1)[xyzz] )
 * 	(  (f0_x1)[xyzx] * (f0_y1)[xyzy] )
 )
 )
 ;

((shJ1)[	(  	(  	(  	(  3 * allidx )
 + 2 )
 * IDX_LOCAL_XLEN )
 + __idx )
] = 	(  (shJ1)[	(  	(  	(  	(  3 * allidx )
 + 2 )
 * IDX_LOCAL_XLEN )
 + __idx )
] + 	(  	(  Tori_X0 / 	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 )
 * 	(  Charge0 * Jz )
 )
 )
);
}
}}
}}
}}}
}{
	long  g ;

	for ((g = 0) ; 	(  g < numcp )
 ; (g = 	(  g + 1 )
))
	{
}
}{
	long  inner_step ;

	for ((inner_step = 0) ; 	(  inner_step < numcp )
 ; (inner_step = 	(  inner_step + 1 )
))
	{
{
	long  inner_g ;

	for ((inner_g = 0) ; 	(  inner_g < 6 )
 ; (inner_g = 	(  inner_g + 1 )
))
	{
((	(  	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
 + 	(  iba_tmp * 6 )
 )
)[	(  	(  inner_step * 6 )
 + inner_g )
] = (	(  local_particle_head + 	(  0 * 6 )
 )
)[	(  	(  inner_step * 6 )
 + inner_g )
]);
}
}}
}0;
}
}{
	long  lg = 0 ;

	__syncthreads (  )
;
	for (lg=0 ; 	(  	(  lg + __idx )
 < 375 )
 ; (lg = 	(  lg + __xlen )
))
	{
	double  inctmp = 0 ;

{
	long  i ;

	for ((i = 0) ; 	(  i < IDX_LOCAL_XLEN )
 ; (i = 	(  i + 1 )
))
	{
(inctmp = 	(  inctmp + (shJ1)[	(  	(  	(  lg + __idx )
 * IDX_LOCAL_XLEN )
 + i )
] )
);
}
}((shJ0)[	(  lg + __idx )
] = 	(  (shJ0)[	(  lg + __idx )
] + inctmp )
);
}
	__syncthreads (  )
;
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
