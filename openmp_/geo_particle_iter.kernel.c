#include <omp.h> 
#include <math.h>

#include <math.h>
#include <assert.h>
#include <stdio.h>
#define IDX_OPT_MAX 1
#include <immintrin.h>

int  openmp_floorx (double  x ){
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
#define IDX_LOCAL_XLEN 1
void  openmp_geo_rel_1st_fwd_scmc_kernel (double *  inoutput ,int *  xyzw ,double *  cu_cache ,int *  cu_xyzw ,int *  xoffset ,int *  yoffset ,int *  zoffset ,double *  fieldE ,double *  fieldB ,double *  fieldB1 ,double *  FoutJ ,long  XLEN ,long  YLEN ,long  ZLEN ,int  ovlp ,long  numvec ,int  num_ele ,long  grid_cache_len ,long  cu_cache_length ,double  DELTA_X ,double  DELTA_Y ,double  DELTA_Z ,double  Mass0 ,double  Charge0 ,double  Deltat ,double  Tori_X0 ,double  Solve_Err ,long  scmc_internal_g_idy ,long  scmc_internal_g_ylen ){
	const long  pscmc_compute_unit_id = 	omp_get_thread_num (  )
 ;

	const long  pscmc_num_compute_units = 	omp_get_num_threads (  )
 ;

	const long  __idx = 0 ;

	const long  __idy = scmc_internal_g_idy ;

	const long  __xlen = 1 ;

	const long  __ylen = scmc_internal_g_ylen ;

	const long  __global_idx = 	(  __idx + 	(  __idy * __xlen )
 )
 ;

	void *   call_stack_pointer  [4];
	int  cur_frame_num = 0 ;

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

	double   shB0  [375];
	double   shB1  [375];
	double   shE0  [375];
	double   shJ0  [375];
	double *  particle_head_general ;

	int  load0 ;

	int  new_load ;

	int  global_idy_tmp ;

	goto beg_prog;
	core_fun:

{
	int  __idy = global_idy_tmp ;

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

	int  Midx = ((use_local_particle_position)?(	floor ( (particle_head_general)[0] )
):(mdx)) ;

	int  Midy = ((use_local_particle_position)?(	floor ( (particle_head_general)[1] )
):(mdy)) ;

	int  Midz = ((use_local_particle_position)?(	floor ( (particle_head_general)[2] )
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
	long  MYGEN112 = 0 ;

	for (0 ; 	(  MYGEN112 < 	(  3 * 5 )
 )
 ; (MYGEN112 = 	(  MYGEN112 + __xlen )
))
	{
	int  ridx = 	(  MYGEN112 + __idx )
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
	long  MYGEN114 = 0 ;

	for (0 ; 	(  MYGEN114 < 	(  3 * 5 )
 )
 ; (MYGEN114 = 	(  MYGEN114 + __xlen )
))
	{
	int  ridx = 	(  MYGEN114 + __idx )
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
	long  MYGEN116 = 0 ;

	for (0 ; 	(  MYGEN116 < 	(  3 * 5 )
 )
 ; (MYGEN116 = 	(  MYGEN116 + __xlen )
))
	{
	int  ridx = 	(  MYGEN116 + __idx )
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
	long  MYGEN118 = 0 ;

	for (0 ; 	(  MYGEN118 < 	(  3 * 5 )
 )
 ; (MYGEN118 = 	(  MYGEN118 + __xlen )
))
	{
	int  ridx = 	(  MYGEN118 + __idx )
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

	double (*local_particle_head)[6];
(local_particle_head = particle_head_general);
{
{
	long  g ;

	for ((g = 0) ; 	(  g < 	(  load0 - 	(  4 - 1 )
 )
 )
 ; (g = 	(  g + 4 )
))
	{
	__m256d   VPFX_a_f  [	(  1 * 3 )
];
	double  (* a_f ) [4];
(a_f = VPFX_a_f);
{
	__m256d   VPFX_vx0  [1];
	double *  vx0 = VPFX_vx0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((vx0)[inner_var_G0] = ((local_particle_head)[	(  g + inner_var_G0 )
])[3]);
}
}	__m256d   VPFX_vy0  [1];
	double *  vy0 = VPFX_vy0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((vy0)[inner_var_G0] = ((local_particle_head)[	(  g + inner_var_G0 )
])[4]);
}
}	__m256d   VPFX_vz0  [1];
	double *  vz0 = VPFX_vz0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((vz0)[inner_var_G0] = ((local_particle_head)[	(  g + inner_var_G0 )
])[5]);
}
}	__m256d   VPFX_xx1  [1];
	double *  xx1 = VPFX_xx1 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((xx1)[inner_var_G0] = 	(  ((local_particle_head)[	(  g + inner_var_G0 )
])[0] - 5.00000000000000000e-01 )
);
}
}	__m256d   VPFX_xy1  [1];
	double *  xy1 = VPFX_xy1 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((xy1)[inner_var_G0] = 	(  ((local_particle_head)[	(  g + inner_var_G0 )
])[1] - 5.00000000000000000e-01 )
);
}
}	__m256d   VPFX_xz1  [1];
	double *  xz1 = VPFX_xz1 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((xz1)[inner_var_G0] = 	(  ((local_particle_head)[	(  g + inner_var_G0 )
])[2] - 5.00000000000000000e-01 )
);
}
}	__m256d   VPFX_xx0  [1];
	double *  xx0 = VPFX_xx0 ;

((VPFX_xx0)[0] = 	(  (VPFX_xx1)[0] - 	(  Deltat * (VPFX_vx0)[0] )
 )
);
	__m256d   VPFX_xy0  [1];
	double *  xy0 = VPFX_xy0 ;

((VPFX_xy0)[0] = 	(  (VPFX_xy1)[0] - 	(  Deltat * (VPFX_vy0)[0] )
 )
);
	__m256d   VPFX_xz0  [1];
	double *  xz0 = VPFX_xz0 ;

((VPFX_xz0)[0] = 	(  (VPFX_xz1)[0] - 	(  Deltat * (VPFX_vz0)[0] )
 )
);
	__m256d   VPFX_Midx0  [1];
	double *  Midx0 = VPFX_Midx0 ;

((VPFX_Midx0)[0] = 	_mm256_floor_pd ( (VPFX_xx0)[0] )
);
	__m256d   VPFX_Midy0  [1];
	double *  Midy0 = VPFX_Midy0 ;

((VPFX_Midy0)[0] = 	_mm256_floor_pd ( (VPFX_xy0)[0] )
);
	__m256d   VPFX_Midz0  [1];
	double *  Midz0 = VPFX_Midz0 ;

((VPFX_Midz0)[0] = 	_mm256_floor_pd ( (VPFX_xz0)[0] )
);
	__m256d   VPFX_Midx1  [1];
	double *  Midx1 = VPFX_Midx1 ;

((VPFX_Midx1)[0] = 	_mm256_floor_pd ( (VPFX_xx1)[0] )
);
	__m256d   VPFX_Midy1  [1];
	double *  Midy1 = VPFX_Midy1 ;

((VPFX_Midy1)[0] = 	_mm256_floor_pd ( (VPFX_xy1)[0] )
);
	__m256d   VPFX_Midz1  [1];
	double *  Midz1 = VPFX_Midz1 ;

((VPFX_Midz1)[0] = 	_mm256_floor_pd ( (VPFX_xz1)[0] )
);
	__m256d   VPFX_rx0  [1];
	double *  rx0 = VPFX_rx0 ;

((VPFX_rx0)[0] = 	(  (VPFX_xx0)[0] - (VPFX_Midx0)[0] )
);
	__m256d   VPFX_ry0  [1];
	double *  ry0 = VPFX_ry0 ;

((VPFX_ry0)[0] = 	(  (VPFX_xy0)[0] - (VPFX_Midy0)[0] )
);
	__m256d   VPFX_rz0  [1];
	double *  rz0 = VPFX_rz0 ;

((VPFX_rz0)[0] = 	(  (VPFX_xz0)[0] - (VPFX_Midz0)[0] )
);
	__m256d   VPFX_rx1  [1];
	double *  rx1 = VPFX_rx1 ;

((VPFX_rx1)[0] = 	(  (VPFX_xx1)[0] - (VPFX_Midx1)[0] )
);
	__m256d   VPFX_ry1  [1];
	double *  ry1 = VPFX_ry1 ;

((VPFX_ry1)[0] = 	(  (VPFX_xy1)[0] - (VPFX_Midy1)[0] )
);
	__m256d   VPFX_rz1  [1];
	double *  rz1 = VPFX_rz1 ;

((VPFX_rz1)[0] = 	(  (VPFX_xz1)[0] - (VPFX_Midz1)[0] )
);
	__m256d   VPFX_X0  [1];
	double *  X0 = VPFX_X0 ;

((VPFX_X0)[0] = (VPFX_xx0)[0]);
	__m256d   VPFX_X1  [1];
	double *  X1 = VPFX_X1 ;

((VPFX_X1)[0] = (VPFX_xx1)[0]);
	__m256d   VPFX_Y0  [1];
	double *  Y0 = VPFX_Y0 ;

((VPFX_Y0)[0] = (VPFX_xy0)[0]);
	__m256d   VPFX_Y1  [1];
	double *  Y1 = VPFX_Y1 ;

((VPFX_Y1)[0] = (VPFX_xy1)[0]);
	__m256d   VPFX_Z0  [1];
	double *  Z0 = VPFX_Z0 ;

((VPFX_Z0)[0] = (VPFX_xz0)[0]);
	__m256d   VPFX_Z1  [1];
	double *  Z1 = VPFX_Z1 ;

((VPFX_Z1)[0] = (VPFX_xz1)[0]);
	__m256d   VPFX_f0_x0  [5];
	double  (* f0_x0 ) [4];
(f0_x0 = VPFX_f0_x0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x0)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f1_x0  [5];
	double  (* f1_x0 ) [4];
(f1_x0 = VPFX_f1_x0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x0)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_if1_x0  [5];
	double  (* if1_x0 ) [4];
(if1_x0 = VPFX_if1_x0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x0)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f0_y0  [5];
	double  (* f0_y0 ) [4];
(f0_y0 = VPFX_f0_y0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y0)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f1_y0  [5];
	double  (* f1_y0 ) [4];
(f1_y0 = VPFX_f1_y0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y0)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_if1_y0  [5];
	double  (* if1_y0 ) [4];
(if1_y0 = VPFX_if1_y0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y0)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f0_z0  [5];
	double  (* f0_z0 ) [4];
(f0_z0 = VPFX_f0_z0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z0)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f1_z0  [5];
	double  (* f1_z0 ) [4];
(f1_z0 = VPFX_f1_z0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z0)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_if1_z0  [5];
	double  (* if1_z0 ) [4];
(if1_z0 = VPFX_if1_z0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z0)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f0_x1  [5];
	double  (* f0_x1 ) [4];
(f0_x1 = VPFX_f0_x1);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x1)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f1_x1  [5];
	double  (* f1_x1 ) [4];
(f1_x1 = VPFX_f1_x1);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x1)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_if1_x1  [5];
	double  (* if1_x1 ) [4];
(if1_x1 = VPFX_if1_x1);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f0_y1  [5];
	double  (* f0_y1 ) [4];
(f0_y1 = VPFX_f0_y1);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y1)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f1_y1  [5];
	double  (* f1_y1 ) [4];
(f1_y1 = VPFX_f1_y1);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y1)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_if1_y1  [5];
	double  (* if1_y1 ) [4];
(if1_y1 = VPFX_if1_y1);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f0_z1  [5];
	double  (* f0_z1 ) [4];
(f0_z1 = VPFX_f0_z1);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z1)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f1_z1  [5];
	double  (* f1_z1 ) [4];
(f1_z1 = VPFX_f1_z1);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z1)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_if1_z1  [5];
	double  (* if1_z1 ) [4];
(if1_z1 = VPFX_if1_z1);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[i])[inner_var_G0] = 0);
}
}}}
}	__m256i   VPFX_ixx0  [1];
	int *  ixx0 = VPFX_ixx0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixx0)[inner_var_G0] = ((	(  (xx0)[inner_var_G0] >= Midx )
)?(1):(0)));
}
}	__m256i   VPFX_ixy0  [1];
	int *  ixy0 = VPFX_ixy0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixy0)[inner_var_G0] = ((	(  (xy0)[inner_var_G0] >= Midy )
)?(1):(0)));
}
}	__m256i   VPFX_ixz0  [1];
	int *  ixz0 = VPFX_ixz0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixz0)[inner_var_G0] = ((	(  (xz0)[inner_var_G0] >= Midz )
)?(1):(0)));
}
}	__m256i   VPFX_ixx1  [1];
	int *  ixx1 = VPFX_ixx1 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixx1)[inner_var_G0] = ((	(  (xx1)[inner_var_G0] >= Midx )
)?(1):(0)));
}
}	__m256i   VPFX_ixy1  [1];
	int *  ixy1 = VPFX_ixy1 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixy1)[inner_var_G0] = ((	(  (xy1)[inner_var_G0] >= Midy )
)?(1):(0)));
}
}	__m256i   VPFX_ixz1  [1];
	int *  ixz1 = VPFX_ixz1 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixz1)[inner_var_G0] = ((	(  (xz1)[inner_var_G0] >= Midz )
)?(1):(0)));
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x0)[0])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x0)[1])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y0)[0])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y0)[1])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z0)[0])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z0)[1])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[0])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[1])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[0])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[1])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[0])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[1])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x0)[	(  0 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx0)[inner_var_G0] )
 )
 , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x0)[	(  0 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx0)[inner_var_G0] )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x0)[	(  0 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx0)[inner_var_G0] )
 )
 , 2 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x0)[	(  1 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx0)[inner_var_G0] )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx0)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x0)[	(  1 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx0)[inner_var_G0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx0)[inner_var_G0] )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x0)[	(  1 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	pow ( (rx0)[inner_var_G0] , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rx0)[inner_var_G0] )
 + 	pow ( (rx0)[inner_var_G0] , 2 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x0)[	(  2 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rx0)[inner_var_G0] )
 + 	pow ( (rx0)[inner_var_G0] , 2 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x0)[	(  2 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * (rx0)[inner_var_G0] )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x0)[	(  2 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rx0)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x0)[	(  3 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rx0)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y0)[	(  0 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry0)[inner_var_G0] )
 )
 , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y0)[	(  0 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry0)[inner_var_G0] )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y0)[	(  0 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry0)[inner_var_G0] )
 )
 , 2 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y0)[	(  1 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry0)[inner_var_G0] )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry0)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y0)[	(  1 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry0)[inner_var_G0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry0)[inner_var_G0] )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y0)[	(  1 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	pow ( (ry0)[inner_var_G0] , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (ry0)[inner_var_G0] )
 + 	pow ( (ry0)[inner_var_G0] , 2 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y0)[	(  2 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (ry0)[inner_var_G0] )
 + 	pow ( (ry0)[inner_var_G0] , 2 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y0)[	(  2 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * (ry0)[inner_var_G0] )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y0)[	(  2 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (ry0)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y0)[	(  3 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (ry0)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z0)[	(  0 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz0)[inner_var_G0] )
 )
 , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z0)[	(  0 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz0)[inner_var_G0] )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z0)[	(  0 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz0)[inner_var_G0] )
 )
 , 2 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z0)[	(  1 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz0)[inner_var_G0] )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz0)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z0)[	(  1 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz0)[inner_var_G0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz0)[inner_var_G0] )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z0)[	(  1 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	pow ( (rz0)[inner_var_G0] , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rz0)[inner_var_G0] )
 + 	pow ( (rz0)[inner_var_G0] , 2 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z0)[	(  2 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rz0)[inner_var_G0] )
 + 	pow ( (rz0)[inner_var_G0] , 2 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z0)[	(  2 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * (rz0)[inner_var_G0] )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z0)[	(  2 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rz0)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z0)[	(  3 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rz0)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x1)[	(  0 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x1)[	(  0 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[	(  0 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 , 2 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x1)[	(  1 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x1)[	(  1 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[	(  1 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	pow ( (rx1)[inner_var_G0] , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rx1)[inner_var_G0] )
 + 	pow ( (rx1)[inner_var_G0] , 2 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x1)[	(  2 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rx1)[inner_var_G0] )
 + 	pow ( (rx1)[inner_var_G0] , 2 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x1)[	(  2 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * (rx1)[inner_var_G0] )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[	(  2 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rx1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x1)[	(  3 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rx1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y1)[	(  0 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y1)[	(  0 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[	(  0 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 , 2 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y1)[	(  1 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y1)[	(  1 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[	(  1 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	pow ( (ry1)[inner_var_G0] , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (ry1)[inner_var_G0] )
 + 	pow ( (ry1)[inner_var_G0] , 2 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y1)[	(  2 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (ry1)[inner_var_G0] )
 + 	pow ( (ry1)[inner_var_G0] , 2 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y1)[	(  2 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * (ry1)[inner_var_G0] )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[	(  2 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (ry1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y1)[	(  3 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (ry1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z1)[	(  0 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z1)[	(  0 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[	(  0 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 , 2 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z1)[	(  1 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z1)[	(  1 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[	(  1 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	pow ( (rz1)[inner_var_G0] , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rz1)[inner_var_G0] )
 + 	pow ( (rz1)[inner_var_G0] , 2 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z1)[	(  2 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rz1)[inner_var_G0] )
 + 	pow ( (rz1)[inner_var_G0] , 2 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z1)[	(  2 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * (rz1)[inner_var_G0] )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[	(  2 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rz1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z1)[	(  3 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rz1)[inner_var_G0] , 2 )
 )
);
}
}	__m256d   VPFX_Ex1  [1];
	double *  Ex1 = VPFX_Ex1 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shE0)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (VPFX_f1_x1)[	(  	(  xyzx * 1 )
 + 0 )
] * 	(  (VPFX_f0_y1)[	(  	(  xyzy * 1 )
 + 0 )
] * (VPFX_f0_z1)[	(  	(  xyzz * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((Ex1)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}	__m256d   VPFX_Ey1  [1];
	double *  Ey1 = VPFX_Ey1 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shE0)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (VPFX_f1_y1)[	(  	(  xyzy * 1 )
 + 0 )
] * 	(  (VPFX_f0_x1)[	(  	(  xyzx * 1 )
 + 0 )
] * (VPFX_f0_z1)[	(  	(  xyzz * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((Ey1)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}	__m256d   VPFX_Ez1  [1];
	double *  Ez1 = VPFX_Ez1 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shE0)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (VPFX_f1_z1)[	(  	(  xyzz * 1 )
 + 0 )
] * 	(  (VPFX_f0_x1)[	(  	(  xyzx * 1 )
 + 0 )
] * (VPFX_f0_y1)[	(  	(  xyzy * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((Ez1)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}	__m256d   VPFX_res_0  [1];
	double *  res_0 = VPFX_res_0 ;

	__m256d   VPFX_res_1  [1];
	double *  res_1 = VPFX_res_1 ;

	__m256d   VPFX_res_2  [1];
	double *  res_2 = VPFX_res_2 ;

{
	__m256d   VPFX_B0y_intzX1Y1Z0Z1  [1];
	double *  B0y_intzX1Y1Z0Z1 = VPFX_B0y_intzX1Y1Z0Z1 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB0)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (VPFX_f0_y1)[	(  	(  xyzy * 1 )
 + 0 )
] * 	(  	(  (VPFX_if1_z1)[	(  	(  xyzz * 1 )
 + 0 )
] - (VPFX_if1_z0)[	(  	(  xyzz * 1 )
 + 0 )
] )
 * (VPFX_f1_x1)[	(  	(  xyzx * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B0y_intzX1Y1Z0Z1)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}	__m256d   VPFX_B0z_intyX1Y0Z0Y1  [1];
	double *  B0z_intyX1Y0Z0Y1 = VPFX_B0z_intyX1Y0Z0Y1 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB0)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (VPFX_f0_z0)[	(  	(  xyzz * 1 )
 + 0 )
] * 	(  	(  (VPFX_if1_y1)[	(  	(  xyzy * 1 )
 + 0 )
] - (VPFX_if1_y0)[	(  	(  xyzy * 1 )
 + 0 )
] )
 * (VPFX_f1_x1)[	(  	(  xyzx * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B0z_intyX1Y0Z0Y1)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}((VPFX_res_0)[0] = 	(  	(  Charge * (VPFX_Ex1)[0] )
 + 	(  	(  Charge * 	(  ({
	(  1.00000000000000000e+00 / DELTAT )
;
}) * 	(  (VPFX_B0z_intyX1Y0Z0Y1)[0] + 	(  -1.00000000000000000e+00 * (VPFX_B0y_intzX1Y1Z0Z1)[0] )
 )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  -2.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 )
 )
 )
 )
 )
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
	__m256d   VPFX_B0x_intzX1Y1Z0Z1  [1];
	double *  B0x_intzX1Y1Z0Z1 = VPFX_B0x_intzX1Y1Z0Z1 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB0)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (VPFX_f0_x1)[	(  	(  xyzx * 1 )
 + 0 )
] * 	(  	(  (VPFX_if1_z1)[	(  	(  xyzz * 1 )
 + 0 )
] - (VPFX_if1_z0)[	(  	(  xyzz * 1 )
 + 0 )
] )
 * (VPFX_f1_y1)[	(  	(  xyzy * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B0x_intzX1Y1Z0Z1)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}((VPFX_res_1)[0] = 	(  	(  Charge * (VPFX_Ey1)[0] )
 + 	(  	(  Charge * 	(  ({
	(  1.00000000000000000e+00 / DELTAT )
;
}) * (VPFX_B0x_intzX1Y1Z0Z1)[0] )
 )
 + 	(  Mass * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 )
 )
 )
 )
 )
 )
 )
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
}((VPFX_res_2)[0] = 	(  	(  Charge * (VPFX_Ez1)[0] )
 + 	(  Mass * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 )
 )
 )
 )
 )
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
	__m256d   VPFX_X2  [1];
	double *  X2 = VPFX_X2 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((X2)[inner_var_G0] = 	(  	(  2 * (xx1)[inner_var_G0] )
 - (xx0)[inner_var_G0] )
);
}
}	__m256d   VPFX_Y2  [1];
	double *  Y2 = VPFX_Y2 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((Y2)[inner_var_G0] = 	(  	(  2 * (xy1)[inner_var_G0] )
 - (xy0)[inner_var_G0] )
);
}
}	__m256d   VPFX_Z2  [1];
	double *  Z2 = VPFX_Z2 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((Z2)[inner_var_G0] = 	(  	(  2 * (xz1)[inner_var_G0] )
 - (xz0)[inner_var_G0] )
);
}
}	__m256d   VPFX_f0_x2  [5];
	double  (* f0_x2 ) [4];
(f0_x2 = VPFX_f0_x2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f1_x2  [5];
	double  (* f1_x2 ) [4];
(f1_x2 = VPFX_f1_x2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_if1_x2  [5];
	double  (* if1_x2 ) [4];
(if1_x2 = VPFX_if1_x2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_df0_x2  [5];
	double  (* df0_x2 ) [4];
(df0_x2 = VPFX_df0_x2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((df0_x2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_dif1_x2  [5];
	double  (* dif1_x2 ) [4];
(dif1_x2 = VPFX_dif1_x2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((dif1_x2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f0_y2  [5];
	double  (* f0_y2 ) [4];
(f0_y2 = VPFX_f0_y2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f1_y2  [5];
	double  (* f1_y2 ) [4];
(f1_y2 = VPFX_f1_y2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_if1_y2  [5];
	double  (* if1_y2 ) [4];
(if1_y2 = VPFX_if1_y2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_df0_y2  [5];
	double  (* df0_y2 ) [4];
(df0_y2 = VPFX_df0_y2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((df0_y2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_dif1_y2  [5];
	double  (* dif1_y2 ) [4];
(dif1_y2 = VPFX_dif1_y2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((dif1_y2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f0_z2  [5];
	double  (* f0_z2 ) [4];
(f0_z2 = VPFX_f0_z2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f1_z2  [5];
	double  (* f1_z2 ) [4];
(f1_z2 = VPFX_f1_z2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_if1_z2  [5];
	double  (* if1_z2 ) [4];
(if1_z2 = VPFX_if1_z2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_df0_z2  [5];
	double  (* df0_z2 ) [4];
(df0_z2 = VPFX_df0_z2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((df0_z2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_dif1_z2  [5];
	double  (* dif1_z2 ) [4];
(dif1_z2 = VPFX_dif1_z2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((dif1_z2)[i])[inner_var_G0] = 0);
}
}}}
}{
	__m256i   VPFX_ixx0  [1];
	int *  ixx0 = VPFX_ixx0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixx0)[inner_var_G0] = ((	(  (xx0)[inner_var_G0] >= Midx )
)?(1):(0)));
}
}	__m256i   VPFX_ixy0  [1];
	int *  ixy0 = VPFX_ixy0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixy0)[inner_var_G0] = ((	(  (xy0)[inner_var_G0] >= Midy )
)?(1):(0)));
}
}	__m256i   VPFX_ixz0  [1];
	int *  ixz0 = VPFX_ixz0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixz0)[inner_var_G0] = ((	(  (xz0)[inner_var_G0] >= Midz )
)?(1):(0)));
}
}	__m256i   VPFX_ixx1  [1];
	int *  ixx1 = VPFX_ixx1 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixx1)[inner_var_G0] = ((	(  (xx1)[inner_var_G0] >= Midx )
)?(1):(0)));
}
}	__m256i   VPFX_ixy1  [1];
	int *  ixy1 = VPFX_ixy1 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixy1)[inner_var_G0] = ((	(  (xy1)[inner_var_G0] >= Midy )
)?(1):(0)));
}
}	__m256i   VPFX_ixz1  [1];
	int *  ixz1 = VPFX_ixz1 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixz1)[inner_var_G0] = ((	(  (xz1)[inner_var_G0] >= Midz )
)?(1):(0)));
}
}}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[0])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[1])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[0])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[1])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[0])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[1])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x1)[	(  0 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x1)[	(  0 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[	(  0 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 , 2 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x1)[	(  1 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x1)[	(  1 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[	(  1 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	pow ( (rx1)[inner_var_G0] , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rx1)[inner_var_G0] )
 + 	pow ( (rx1)[inner_var_G0] , 2 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x1)[	(  2 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rx1)[inner_var_G0] )
 + 	pow ( (rx1)[inner_var_G0] , 2 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x1)[	(  2 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * (rx1)[inner_var_G0] )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[	(  2 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rx1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x1)[	(  3 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rx1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y1)[	(  0 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y1)[	(  0 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[	(  0 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 , 2 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y1)[	(  1 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y1)[	(  1 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[	(  1 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	pow ( (ry1)[inner_var_G0] , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (ry1)[inner_var_G0] )
 + 	pow ( (ry1)[inner_var_G0] , 2 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y1)[	(  2 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (ry1)[inner_var_G0] )
 + 	pow ( (ry1)[inner_var_G0] , 2 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y1)[	(  2 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * (ry1)[inner_var_G0] )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[	(  2 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (ry1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y1)[	(  3 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (ry1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z1)[	(  0 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z1)[	(  0 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[	(  0 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 , 2 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z1)[	(  1 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z1)[	(  1 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[	(  1 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	pow ( (rz1)[inner_var_G0] , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rz1)[inner_var_G0] )
 + 	pow ( (rz1)[inner_var_G0] , 2 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z1)[	(  2 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rz1)[inner_var_G0] )
 + 	pow ( (rz1)[inner_var_G0] , 2 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z1)[	(  2 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * (rz1)[inner_var_G0] )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[	(  2 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rz1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z1)[	(  3 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rz1)[inner_var_G0] , 2 )
 )
);
}
}{
	double  maxerr ;

(maxerr = 0.00000000000000000e+00);
	__m256d   VPFX_RPL00  [1];
	double *  RPL00 = VPFX_RPL00 ;

	__m256d   VPFX_RPL10  [1];
	double *  RPL10 = VPFX_RPL10 ;

	__m256d   VPFX_RPL20  [1];
	double *  RPL20 = VPFX_RPL20 ;

	__m256d   VPFX_RES  [3];
	double  (* RES ) [4];
(RES = VPFX_RES);
	__m256d   VPFX_L_RES  [3];
	double  (* L_RES ) [4];
(L_RES = VPFX_L_RES);
	__m256d   VPFX_JAC  [9];
	double  (* JAC ) [4];
(JAC = VPFX_JAC);
	__m256d   VPFX_IJAC  [9];
	double  (* IJAC ) [4];
(IJAC = VPFX_IJAC);
	__m256d   VPFX_simd_zero  [1];
	double *  simd_zero = VPFX_simd_zero ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((simd_zero)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  z ;


#pragma clang loop vectorize(disable)
	for ((z = 0) ; 	(  z < 32 )
 ; (z = 	(  z + 1 )
))
	{
{
{
	__m256d   VPFX_xx2  [1];
	double *  xx2 = VPFX_xx2 ;

((VPFX_xx2)[0] = (VPFX_X2)[0]);
	__m256d   VPFX_xy2  [1];
	double *  xy2 = VPFX_xy2 ;

((VPFX_xy2)[0] = (VPFX_Y2)[0]);
	__m256d   VPFX_xz2  [1];
	double *  xz2 = VPFX_xz2 ;

((VPFX_xz2)[0] = (VPFX_Z2)[0]);
	__m256d   VPFX_Midx2  [1];
	double *  Midx2 = VPFX_Midx2 ;

((VPFX_Midx2)[0] = 	_mm256_floor_pd ( (VPFX_xx2)[0] )
);
	__m256d   VPFX_Midy2  [1];
	double *  Midy2 = VPFX_Midy2 ;

((VPFX_Midy2)[0] = 	_mm256_floor_pd ( (VPFX_xy2)[0] )
);
	__m256d   VPFX_Midz2  [1];
	double *  Midz2 = VPFX_Midz2 ;

((VPFX_Midz2)[0] = 	_mm256_floor_pd ( (VPFX_xz2)[0] )
);
	__m256d   VPFX_rx2  [1];
	double *  rx2 = VPFX_rx2 ;

((VPFX_rx2)[0] = 	(  (VPFX_xx2)[0] - (VPFX_Midx2)[0] )
);
	__m256d   VPFX_ry2  [1];
	double *  ry2 = VPFX_ry2 ;

((VPFX_ry2)[0] = 	(  (VPFX_xy2)[0] - (VPFX_Midy2)[0] )
);
	__m256d   VPFX_rz2  [1];
	double *  rz2 = VPFX_rz2 ;

((VPFX_rz2)[0] = 	(  (VPFX_xz2)[0] - (VPFX_Midz2)[0] )
);
((VPFX_RPL00)[0] = 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
);
((VPFX_RPL10)[0] = 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
);
((VPFX_RPL20)[0] = 	(  	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * (VPFX_RPL10)[0] )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 * ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * (VPFX_RPL10)[0] )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
;
}) )
 * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * (VPFX_RPL10)[0] )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_f0_x2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_f1_x2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_if1_x2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_df0_x2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_dif1_x2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_f0_y2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_f1_y2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_if1_y2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_df0_y2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_dif1_y2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_f0_z2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_f1_z2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_if1_z2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_df0_z2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_dif1_z2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}((VPFX_if1_x2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  1 - ((__m256d ){}) )
);
((VPFX_if1_x2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  1 - ((__m256d ){}) )
);
((VPFX_if1_y2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  1 - ((__m256d ){}) )
);
((VPFX_if1_y2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  1 - ((__m256d ){}) )
);
((VPFX_if1_z2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  1 - ((__m256d ){}) )
);
((VPFX_if1_z2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  1 - ((__m256d ){}) )
);
	__m256d   VPFX_ixx2  [1];
	double *  ixx2 = VPFX_ixx2 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixx2)[inner_var_G0] = 	(  (xx2)[inner_var_G0] >= Midx )
);
}
}	__m256d   VPFX_ixy2  [1];
	double *  ixy2 = VPFX_ixy2 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixy2)[inner_var_G0] = 	(  (xy2)[inner_var_G0] >= Midy )
);
}
}	__m256d   VPFX_ixz2  [1];
	double *  ixz2 = VPFX_ixz2 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixz2)[inner_var_G0] = 	(  (xz2)[inner_var_G0] >= Midz )
);
}
}	__m256d   VPFX_f0_0x2_nv_bac  [1];
	double *  f0_0x2_nv_bac = VPFX_f0_0x2_nv_bac ;

((VPFX_f0_0x2_nv_bac)[0] = 	(  2.50000000000000000e-01 * 	(  	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
 )
);
	__m256d   VPFX_df0_0x2_nv_bac  [1];
	double *  df0_0x2_nv_bac = VPFX_df0_0x2_nv_bac ;

((VPFX_df0_0x2_nv_bac)[0] = 	(  -5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
);
	__m256d   VPFX_dif1_0x2_nv_bac  [1];
	double *  dif1_0x2_nv_bac = VPFX_dif1_0x2_nv_bac ;

((VPFX_dif1_0x2_nv_bac)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
);
	__m256d   VPFX_f1_0x2_nv_bac  [1];
	double *  f1_0x2_nv_bac = VPFX_f1_0x2_nv_bac ;

((VPFX_f1_0x2_nv_bac)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
);
	__m256d   VPFX_if1_0x2_nv_bac  [1];
	double *  if1_0x2_nv_bac = VPFX_if1_0x2_nv_bac ;

((VPFX_if1_0x2_nv_bac)[0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	(  	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
 )
 )
);
	__m256d   VPFX_f0_1x2_nv_bac  [1];
	double *  f0_1x2_nv_bac = VPFX_f0_1x2_nv_bac ;

((VPFX_f0_1x2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
 )
 )
 )
);
	__m256d   VPFX_df0_1x2_nv_bac  [1];
	double *  df0_1x2_nv_bac = VPFX_df0_1x2_nv_bac ;

((VPFX_df0_1x2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
 )
 )
);
	__m256d   VPFX_dif1_1x2_nv_bac  [1];
	double *  dif1_1x2_nv_bac = VPFX_dif1_1x2_nv_bac ;

((VPFX_dif1_1x2_nv_bac)[0] = 	(  	(  5.00000000000000000e-01 * (VPFX_rx2)[0] )
 + 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
 )
);
	__m256d   VPFX_f1_1x2_nv_bac  [1];
	double *  f1_1x2_nv_bac = VPFX_f1_1x2_nv_bac ;

((VPFX_f1_1x2_nv_bac)[0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
 )
);
	__m256d   VPFX_if1_1x2_nv_bac  [1];
	double *  if1_1x2_nv_bac = VPFX_if1_1x2_nv_bac ;

((VPFX_if1_1x2_nv_bac)[0] = 	(  	(  2.50000000000000000e-01 * 	(  (VPFX_rx2)[0] * (VPFX_rx2)[0] )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (VPFX_rx2)[0] )
 + 	(  (VPFX_rx2)[0] * (VPFX_rx2)[0] )
 )
 )
 )
 )
);
	__m256d   VPFX_f0_2x2_nv_bac  [1];
	double *  f0_2x2_nv_bac = VPFX_f0_2x2_nv_bac ;

((VPFX_f0_2x2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (VPFX_rx2)[0] )
 + 	(  (VPFX_rx2)[0] * (VPFX_rx2)[0] )
 )
 )
 )
);
	__m256d   VPFX_df0_2x2_nv_bac  [1];
	double *  df0_2x2_nv_bac = VPFX_df0_2x2_nv_bac ;

((VPFX_df0_2x2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
);
	__m256d   VPFX_dif1_2x2_nv_bac  [1];
	double *  dif1_2x2_nv_bac = VPFX_dif1_2x2_nv_bac ;

((VPFX_dif1_2x2_nv_bac)[0] = 	(  5.00000000000000000e-01 * (VPFX_rx2)[0] )
);
	__m256d   VPFX_f1_2x2_nv_bac  [1];
	double *  f1_2x2_nv_bac = VPFX_f1_2x2_nv_bac ;

((VPFX_f1_2x2_nv_bac)[0] = 	(  5.00000000000000000e-01 * (VPFX_rx2)[0] )
);
	__m256d   VPFX_if1_2x2_nv_bac  [1];
	double *  if1_2x2_nv_bac = VPFX_if1_2x2_nv_bac ;

((VPFX_if1_2x2_nv_bac)[0] = 	(  2.50000000000000000e-01 * 	(  (VPFX_rx2)[0] * (VPFX_rx2)[0] )
 )
);
	__m256d   VPFX_f0_3x2_nv_bac  [1];
	double *  f0_3x2_nv_bac = VPFX_f0_3x2_nv_bac ;

((VPFX_f0_3x2_nv_bac)[0] = 	(  2.50000000000000000e-01 * 	(  (VPFX_rx2)[0] * (VPFX_rx2)[0] )
 )
);
	__m256d   VPFX_df0_3x2_nv_bac  [1];
	double *  df0_3x2_nv_bac = VPFX_df0_3x2_nv_bac ;

((VPFX_df0_3x2_nv_bac)[0] = 	(  5.00000000000000000e-01 * (VPFX_rx2)[0] )
);
	__m256d   VPFX_f0_0y2_nv_bac  [1];
	double *  f0_0y2_nv_bac = VPFX_f0_0y2_nv_bac ;

((VPFX_f0_0y2_nv_bac)[0] = 	(  2.50000000000000000e-01 * 	(  	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
 )
);
	__m256d   VPFX_df0_0y2_nv_bac  [1];
	double *  df0_0y2_nv_bac = VPFX_df0_0y2_nv_bac ;

((VPFX_df0_0y2_nv_bac)[0] = 	(  -5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
);
	__m256d   VPFX_dif1_0y2_nv_bac  [1];
	double *  dif1_0y2_nv_bac = VPFX_dif1_0y2_nv_bac ;

((VPFX_dif1_0y2_nv_bac)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
);
	__m256d   VPFX_f1_0y2_nv_bac  [1];
	double *  f1_0y2_nv_bac = VPFX_f1_0y2_nv_bac ;

((VPFX_f1_0y2_nv_bac)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
);
	__m256d   VPFX_if1_0y2_nv_bac  [1];
	double *  if1_0y2_nv_bac = VPFX_if1_0y2_nv_bac ;

((VPFX_if1_0y2_nv_bac)[0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	(  	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
 )
 )
);
	__m256d   VPFX_f0_1y2_nv_bac  [1];
	double *  f0_1y2_nv_bac = VPFX_f0_1y2_nv_bac ;

((VPFX_f0_1y2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
 )
 )
 )
);
	__m256d   VPFX_df0_1y2_nv_bac  [1];
	double *  df0_1y2_nv_bac = VPFX_df0_1y2_nv_bac ;

((VPFX_df0_1y2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
 )
 )
);
	__m256d   VPFX_dif1_1y2_nv_bac  [1];
	double *  dif1_1y2_nv_bac = VPFX_dif1_1y2_nv_bac ;

((VPFX_dif1_1y2_nv_bac)[0] = 	(  	(  5.00000000000000000e-01 * (VPFX_ry2)[0] )
 + 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
 )
);
	__m256d   VPFX_f1_1y2_nv_bac  [1];
	double *  f1_1y2_nv_bac = VPFX_f1_1y2_nv_bac ;

((VPFX_f1_1y2_nv_bac)[0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
 )
);
	__m256d   VPFX_if1_1y2_nv_bac  [1];
	double *  if1_1y2_nv_bac = VPFX_if1_1y2_nv_bac ;

((VPFX_if1_1y2_nv_bac)[0] = 	(  	(  2.50000000000000000e-01 * 	(  (VPFX_ry2)[0] * (VPFX_ry2)[0] )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (VPFX_ry2)[0] )
 + 	(  (VPFX_ry2)[0] * (VPFX_ry2)[0] )
 )
 )
 )
 )
);
	__m256d   VPFX_f0_2y2_nv_bac  [1];
	double *  f0_2y2_nv_bac = VPFX_f0_2y2_nv_bac ;

((VPFX_f0_2y2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (VPFX_ry2)[0] )
 + 	(  (VPFX_ry2)[0] * (VPFX_ry2)[0] )
 )
 )
 )
);
	__m256d   VPFX_df0_2y2_nv_bac  [1];
	double *  df0_2y2_nv_bac = VPFX_df0_2y2_nv_bac ;

((VPFX_df0_2y2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
);
	__m256d   VPFX_dif1_2y2_nv_bac  [1];
	double *  dif1_2y2_nv_bac = VPFX_dif1_2y2_nv_bac ;

((VPFX_dif1_2y2_nv_bac)[0] = 	(  5.00000000000000000e-01 * (VPFX_ry2)[0] )
);
	__m256d   VPFX_f1_2y2_nv_bac  [1];
	double *  f1_2y2_nv_bac = VPFX_f1_2y2_nv_bac ;

((VPFX_f1_2y2_nv_bac)[0] = 	(  5.00000000000000000e-01 * (VPFX_ry2)[0] )
);
	__m256d   VPFX_if1_2y2_nv_bac  [1];
	double *  if1_2y2_nv_bac = VPFX_if1_2y2_nv_bac ;

((VPFX_if1_2y2_nv_bac)[0] = 	(  2.50000000000000000e-01 * 	(  (VPFX_ry2)[0] * (VPFX_ry2)[0] )
 )
);
	__m256d   VPFX_f0_3y2_nv_bac  [1];
	double *  f0_3y2_nv_bac = VPFX_f0_3y2_nv_bac ;

((VPFX_f0_3y2_nv_bac)[0] = 	(  2.50000000000000000e-01 * 	(  (VPFX_ry2)[0] * (VPFX_ry2)[0] )
 )
);
	__m256d   VPFX_df0_3y2_nv_bac  [1];
	double *  df0_3y2_nv_bac = VPFX_df0_3y2_nv_bac ;

((VPFX_df0_3y2_nv_bac)[0] = 	(  5.00000000000000000e-01 * (VPFX_ry2)[0] )
);
	__m256d   VPFX_f0_0z2_nv_bac  [1];
	double *  f0_0z2_nv_bac = VPFX_f0_0z2_nv_bac ;

((VPFX_f0_0z2_nv_bac)[0] = 	(  2.50000000000000000e-01 * 	(  	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
 )
);
	__m256d   VPFX_df0_0z2_nv_bac  [1];
	double *  df0_0z2_nv_bac = VPFX_df0_0z2_nv_bac ;

((VPFX_df0_0z2_nv_bac)[0] = 	(  -5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
);
	__m256d   VPFX_dif1_0z2_nv_bac  [1];
	double *  dif1_0z2_nv_bac = VPFX_dif1_0z2_nv_bac ;

((VPFX_dif1_0z2_nv_bac)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
);
	__m256d   VPFX_f1_0z2_nv_bac  [1];
	double *  f1_0z2_nv_bac = VPFX_f1_0z2_nv_bac ;

((VPFX_f1_0z2_nv_bac)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
);
	__m256d   VPFX_if1_0z2_nv_bac  [1];
	double *  if1_0z2_nv_bac = VPFX_if1_0z2_nv_bac ;

((VPFX_if1_0z2_nv_bac)[0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	(  	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
 )
 )
);
	__m256d   VPFX_f0_1z2_nv_bac  [1];
	double *  f0_1z2_nv_bac = VPFX_f0_1z2_nv_bac ;

((VPFX_f0_1z2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
 )
 )
 )
);
	__m256d   VPFX_df0_1z2_nv_bac  [1];
	double *  df0_1z2_nv_bac = VPFX_df0_1z2_nv_bac ;

((VPFX_df0_1z2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
 )
 )
);
	__m256d   VPFX_dif1_1z2_nv_bac  [1];
	double *  dif1_1z2_nv_bac = VPFX_dif1_1z2_nv_bac ;

((VPFX_dif1_1z2_nv_bac)[0] = 	(  	(  5.00000000000000000e-01 * (VPFX_rz2)[0] )
 + 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
 )
);
	__m256d   VPFX_f1_1z2_nv_bac  [1];
	double *  f1_1z2_nv_bac = VPFX_f1_1z2_nv_bac ;

((VPFX_f1_1z2_nv_bac)[0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
 )
);
	__m256d   VPFX_if1_1z2_nv_bac  [1];
	double *  if1_1z2_nv_bac = VPFX_if1_1z2_nv_bac ;

((VPFX_if1_1z2_nv_bac)[0] = 	(  	(  2.50000000000000000e-01 * 	(  (VPFX_rz2)[0] * (VPFX_rz2)[0] )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (VPFX_rz2)[0] )
 + 	(  (VPFX_rz2)[0] * (VPFX_rz2)[0] )
 )
 )
 )
 )
);
	__m256d   VPFX_f0_2z2_nv_bac  [1];
	double *  f0_2z2_nv_bac = VPFX_f0_2z2_nv_bac ;

((VPFX_f0_2z2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (VPFX_rz2)[0] )
 + 	(  (VPFX_rz2)[0] * (VPFX_rz2)[0] )
 )
 )
 )
);
	__m256d   VPFX_df0_2z2_nv_bac  [1];
	double *  df0_2z2_nv_bac = VPFX_df0_2z2_nv_bac ;

((VPFX_df0_2z2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
);
	__m256d   VPFX_dif1_2z2_nv_bac  [1];
	double *  dif1_2z2_nv_bac = VPFX_dif1_2z2_nv_bac ;

((VPFX_dif1_2z2_nv_bac)[0] = 	(  5.00000000000000000e-01 * (VPFX_rz2)[0] )
);
	__m256d   VPFX_f1_2z2_nv_bac  [1];
	double *  f1_2z2_nv_bac = VPFX_f1_2z2_nv_bac ;

((VPFX_f1_2z2_nv_bac)[0] = 	(  5.00000000000000000e-01 * (VPFX_rz2)[0] )
);
	__m256d   VPFX_if1_2z2_nv_bac  [1];
	double *  if1_2z2_nv_bac = VPFX_if1_2z2_nv_bac ;

((VPFX_if1_2z2_nv_bac)[0] = 	(  2.50000000000000000e-01 * 	(  (VPFX_rz2)[0] * (VPFX_rz2)[0] )
 )
);
	__m256d   VPFX_f0_3z2_nv_bac  [1];
	double *  f0_3z2_nv_bac = VPFX_f0_3z2_nv_bac ;

((VPFX_f0_3z2_nv_bac)[0] = 	(  2.50000000000000000e-01 * 	(  (VPFX_rz2)[0] * (VPFX_rz2)[0] )
 )
);
	__m256d   VPFX_df0_3z2_nv_bac  [1];
	double *  df0_3z2_nv_bac = VPFX_df0_3z2_nv_bac ;

((VPFX_df0_3z2_nv_bac)[0] = 	(  5.00000000000000000e-01 * (VPFX_rz2)[0] )
);
((VPFX_f0_x2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_f0_0x2_nv_bac)[0] )
 )
);
((VPFX_df0_x2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_df0_0x2_nv_bac)[0] )
 )
);
((VPFX_dif1_x2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_dif1_0x2_nv_bac)[0] )
 )
);
((VPFX_f1_x2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_f1_0x2_nv_bac)[0] )
 )
);
((VPFX_if1_x2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * 1.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_if1_0x2_nv_bac)[0] )
 )
);
((VPFX_f0_x2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_f0_0x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_f0_1x2_nv_bac)[0] )
 )
);
((VPFX_df0_x2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_df0_0x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_df0_1x2_nv_bac)[0] )
 )
);
((VPFX_dif1_x2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_dif1_0x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_dif1_1x2_nv_bac)[0] )
 )
);
((VPFX_f1_x2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_f1_0x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_f1_1x2_nv_bac)[0] )
 )
);
((VPFX_if1_x2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_if1_0x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_if1_1x2_nv_bac)[0] )
 )
);
((VPFX_f0_x2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_f0_1x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_f0_2x2_nv_bac)[0] )
 )
);
((VPFX_df0_x2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_df0_1x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_df0_2x2_nv_bac)[0] )
 )
);
((VPFX_dif1_x2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_dif1_1x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_dif1_2x2_nv_bac)[0] )
 )
);
((VPFX_f1_x2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_f1_1x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_f1_2x2_nv_bac)[0] )
 )
);
((VPFX_if1_x2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_if1_1x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_if1_2x2_nv_bac)[0] )
 )
);
((VPFX_f0_x2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_f0_2x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_f0_3x2_nv_bac)[0] )
 )
);
((VPFX_df0_x2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_df0_2x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_df0_3x2_nv_bac)[0] )
 )
);
((VPFX_dif1_x2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_dif1_2x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * 0 )
 )
);
((VPFX_f1_x2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_f1_2x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * 0 )
 )
);
((VPFX_if1_x2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_if1_2x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * 0 )
 )
);
((VPFX_f0_x2)[	(  	(  4 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_f0_3x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * 0 )
 )
);
((VPFX_df0_x2)[	(  	(  4 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_df0_3x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * 0 )
 )
);
((VPFX_f0_y2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_f0_0y2_nv_bac)[0] )
 )
);
((VPFX_df0_y2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_df0_0y2_nv_bac)[0] )
 )
);
((VPFX_dif1_y2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_dif1_0y2_nv_bac)[0] )
 )
);
((VPFX_f1_y2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_f1_0y2_nv_bac)[0] )
 )
);
((VPFX_if1_y2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * 1.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_if1_0y2_nv_bac)[0] )
 )
);
((VPFX_f0_y2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_f0_0y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_f0_1y2_nv_bac)[0] )
 )
);
((VPFX_df0_y2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_df0_0y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_df0_1y2_nv_bac)[0] )
 )
);
((VPFX_dif1_y2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_dif1_0y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_dif1_1y2_nv_bac)[0] )
 )
);
((VPFX_f1_y2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_f1_0y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_f1_1y2_nv_bac)[0] )
 )
);
((VPFX_if1_y2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_if1_0y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_if1_1y2_nv_bac)[0] )
 )
);
((VPFX_f0_y2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_f0_1y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_f0_2y2_nv_bac)[0] )
 )
);
((VPFX_df0_y2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_df0_1y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_df0_2y2_nv_bac)[0] )
 )
);
((VPFX_dif1_y2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_dif1_1y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_dif1_2y2_nv_bac)[0] )
 )
);
((VPFX_f1_y2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_f1_1y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_f1_2y2_nv_bac)[0] )
 )
);
((VPFX_if1_y2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_if1_1y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_if1_2y2_nv_bac)[0] )
 )
);
((VPFX_f0_y2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_f0_2y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_f0_3y2_nv_bac)[0] )
 )
);
((VPFX_df0_y2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_df0_2y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_df0_3y2_nv_bac)[0] )
 )
);
((VPFX_dif1_y2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_dif1_2y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * 0 )
 )
);
((VPFX_f1_y2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_f1_2y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * 0 )
 )
);
((VPFX_if1_y2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_if1_2y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * 0 )
 )
);
((VPFX_f0_y2)[	(  	(  4 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_f0_3y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * 0 )
 )
);
((VPFX_df0_y2)[	(  	(  4 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_df0_3y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * 0 )
 )
);
((VPFX_f0_z2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_f0_0z2_nv_bac)[0] )
 )
);
((VPFX_df0_z2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_df0_0z2_nv_bac)[0] )
 )
);
((VPFX_dif1_z2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_dif1_0z2_nv_bac)[0] )
 )
);
((VPFX_f1_z2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_f1_0z2_nv_bac)[0] )
 )
);
((VPFX_if1_z2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * 1.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_if1_0z2_nv_bac)[0] )
 )
);
((VPFX_f0_z2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_f0_0z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_f0_1z2_nv_bac)[0] )
 )
);
((VPFX_df0_z2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_df0_0z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_df0_1z2_nv_bac)[0] )
 )
);
((VPFX_dif1_z2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_dif1_0z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_dif1_1z2_nv_bac)[0] )
 )
);
((VPFX_f1_z2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_f1_0z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_f1_1z2_nv_bac)[0] )
 )
);
((VPFX_if1_z2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_if1_0z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_if1_1z2_nv_bac)[0] )
 )
);
((VPFX_f0_z2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_f0_1z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_f0_2z2_nv_bac)[0] )
 )
);
((VPFX_df0_z2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_df0_1z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_df0_2z2_nv_bac)[0] )
 )
);
((VPFX_dif1_z2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_dif1_1z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_dif1_2z2_nv_bac)[0] )
 )
);
((VPFX_f1_z2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_f1_1z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_f1_2z2_nv_bac)[0] )
 )
);
((VPFX_if1_z2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_if1_1z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_if1_2z2_nv_bac)[0] )
 )
);
((VPFX_f0_z2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_f0_2z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_f0_3z2_nv_bac)[0] )
 )
);
((VPFX_df0_z2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_df0_2z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_df0_3z2_nv_bac)[0] )
 )
);
((VPFX_dif1_z2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_dif1_2z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * 0 )
 )
);
((VPFX_f1_z2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_f1_2z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * 0 )
 )
);
((VPFX_if1_z2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_if1_2z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * 0 )
 )
);
((VPFX_f0_z2)[	(  	(  4 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_f0_3z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * 0 )
 )
);
((VPFX_df0_z2)[	(  	(  4 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_df0_3z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * 0 )
 )
);
}((VPFX_RES)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  2.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_res_0)[0] )
 + (VPFX_simd_zero)[0] )
);
{
	__m256d   VPFX_B1z_intxX1Y1Z1X2  [1];
	double *  B1z_intxX1Y1Z1X2 = VPFX_B1z_intxX1Y1Z1X2 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (VPFX_f0_z1)[	(  	(  xyzz * 1 )
 + 0 )
] * 	(  	(  (VPFX_if1_x2)[	(  	(  xyzx * 1 )
 + 0 )
] - (VPFX_if1_x1)[	(  	(  xyzx * 1 )
 + 0 )
] )
 * (VPFX_f1_y1)[	(  	(  xyzy * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B1z_intxX1Y1Z1X2)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}((VPFX_RES)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  	(  	(  -1.00000000000000000e+00 * 	(  Charge * 	(  ({
	(  1.00000000000000000e+00 / DELTAT )
;
}) * (VPFX_B1z_intxX1Y1Z1X2)[0] )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_res_1)[0] )
 + (VPFX_simd_zero)[0] )
);
}{
	__m256d   VPFX_B1x_intyX2Y1Z1Y2  [1];
	double *  B1x_intyX2Y1Z1Y2 = VPFX_B1x_intyX2Y1Z1Y2 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (VPFX_f0_x2)[	(  	(  xyzx * 1 )
 + 0 )
] * 	(  	(  (VPFX_if1_y2)[	(  	(  xyzy * 1 )
 + 0 )
] - (VPFX_if1_y1)[	(  	(  xyzy * 1 )
 + 0 )
] )
 * (VPFX_f1_z1)[	(  	(  xyzz * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B1x_intyX2Y1Z1Y2)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}	__m256d   VPFX_B1y_intxX1Y1Z1X2  [1];
	double *  B1y_intxX1Y1Z1X2 = VPFX_B1y_intxX1Y1Z1X2 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (VPFX_f0_y1)[	(  	(  xyzy * 1 )
 + 0 )
] * 	(  	(  (VPFX_if1_x2)[	(  	(  xyzx * 1 )
 + 0 )
] - (VPFX_if1_x1)[	(  	(  xyzx * 1 )
 + 0 )
] )
 * (VPFX_f1_z1)[	(  	(  xyzz * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B1y_intxX1Y1Z1X2)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}((VPFX_RES)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  	(  	(  Charge * 	(  ({
	(  1.00000000000000000e+00 / DELTAT )
;
}) * 	(  (VPFX_B1y_intxX1Y1Z1X2)[0] + 	(  -1.00000000000000000e+00 * (VPFX_B1x_intyX2Y1Z1Y2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_res_2)[0] )
 + (VPFX_simd_zero)[0] )
);
}(maxerr = 0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 3 )
 ; (i = 	(  i + 1 )
))
	{
{
	__m256d   VPFX_absvalv  [1];
	double *  absvalv = VPFX_absvalv ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((absvalv)[inner_var_G0] = 	fabs ( ((RES)[i])[inner_var_G0] )
);
}
}	double  absval ;

(absval = 	fmax ( (absvalv)[0] , 	fmax ( (absvalv)[1] , 	fmax ( (absvalv)[2] , (absvalv)[3] )
 )
 )
);
(maxerr = ((	(  absval > maxerr )
)?(absval):(maxerr)));
}}
}	if (  	(  maxerr < Solve_Err )
  ){  
		break;

	}else{
		0;

	 }

((VPFX_JAC)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  	(  2.50000000000000000e-01 * 	(  Mass * 	(  	(  	(  -2.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  (VPFX_RPL00)[0] * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  (VPFX_RPL00)[0] * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  2.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) )
 )
 + 	(  -5.00000000000000000e-01 * 	(  ({
	(  1.00000000000000000e+00 / 	(  Tori_X0 * Tori_X0 )
 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_simd_zero)[0] )
);
{
	__m256d   VPFX_B1z_intx_xX1Y1Z1X2  [1];
	double *  B1z_intx_xX1Y1Z1X2 = VPFX_B1z_intx_xX1Y1Z1X2 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (VPFX_f0_z1)[	(  	(  xyzz * 1 )
 + 0 )
] * 	(  (VPFX_dif1_x2)[	(  	(  xyzx * 1 )
 + 0 )
] * (VPFX_f1_y1)[	(  	(  xyzy * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B1z_intx_xX1Y1Z1X2)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}((VPFX_JAC)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Charge * 	(  ({
	(  1.00000000000000000e+00 / DELTAT )
;
}) * (VPFX_B1z_intx_xX1Y1Z1X2)[0] )
 )
 )
 + 	(  	(  5.00000000000000000e-01 * 	(  Mass * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  	(  -2.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  (VPFX_RPL00)[0] * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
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
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  (VPFX_RPL00)[0] * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_simd_zero)[0] )
);
}{
	__m256d   VPFX_B1x_inty_xX2Y1Z1Y2  [1];
	double *  B1x_inty_xX2Y1Z1Y2 = VPFX_B1x_inty_xX2Y1Z1Y2 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (VPFX_df0_x2)[	(  	(  xyzx * 1 )
 + 0 )
] * 	(  	(  (VPFX_if1_y2)[	(  	(  xyzy * 1 )
 + 0 )
] - (VPFX_if1_y1)[	(  	(  xyzy * 1 )
 + 0 )
] )
 * (VPFX_f1_z1)[	(  	(  xyzz * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B1x_inty_xX2Y1Z1Y2)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}	__m256d   VPFX_B1y_intx_xX1Y1Z1X2  [1];
	double *  B1y_intx_xX1Y1Z1X2 = VPFX_B1y_intx_xX1Y1Z1X2 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (VPFX_f0_y1)[	(  	(  xyzy * 1 )
 + 0 )
] * 	(  (VPFX_dif1_x2)[	(  	(  xyzx * 1 )
 + 0 )
] * (VPFX_f1_z1)[	(  	(  xyzz * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B1y_intx_xX1Y1Z1X2)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}((VPFX_JAC)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  	(  Charge * 	(  ({
	(  1.00000000000000000e+00 / DELTAT )
;
}) * 	(  (VPFX_B1y_intx_xX1Y1Z1X2)[0] + 	(  -1.00000000000000000e+00 * (VPFX_B1x_inty_xX2Y1Z1Y2)[0] )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  Mass * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -2.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  (VPFX_RPL00)[0] * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_simd_zero)[0] )
);
}((VPFX_JAC)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  (VPFX_RPL00)[0] * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + 	(  1.00000000000000000e+00 * 	(  Mass * 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  (VPFX_RPL00)[0] * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_simd_zero)[0] )
);
((VPFX_JAC)[	(  	(  4 * 1 )
 + 0 )
] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  DELTA_Y * 	(  DELTA_Y * 	(  DELTA_Y * DELTA_Y )
 )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * 	(  DELTAT * 	(  DELTAT * DELTAT )
 )
 )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * 	(  (VPFX_RPL00)[0] * 	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 )
 )
 * 	(  	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_simd_zero)[0] )
);
{
	__m256d   VPFX_B1x_inty_yX2Y1Z1Y2  [1];
	double *  B1x_inty_yX2Y1Z1Y2 = VPFX_B1x_inty_yX2Y1Z1Y2 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (VPFX_f0_x2)[	(  	(  xyzx * 1 )
 + 0 )
] * 	(  (VPFX_dif1_y2)[	(  	(  xyzy * 1 )
 + 0 )
] * (VPFX_f1_z1)[	(  	(  xyzz * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B1x_inty_yX2Y1Z1Y2)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}((VPFX_JAC)[	(  	(  5 * 1 )
 + 0 )
] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Charge * 	(  ({
	(  1.00000000000000000e+00 / DELTAT )
;
}) * (VPFX_B1x_inty_yX2Y1Z1Y2)[0] )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * 	(  DELTAT * 	(  DELTAT * DELTAT )
 )
 )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_simd_zero)[0] )
);
}((VPFX_JAC)[	(  	(  6 * 1 )
 + 0 )
] = 	(  	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  2.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  (VPFX_RPL00)[0] * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_simd_zero)[0] )
);
((VPFX_JAC)[	(  	(  7 * 1 )
 + 0 )
] = 	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * 	(  DELTAT * 	(  DELTAT * DELTAT )
 )
 )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_simd_zero)[0] )
);
((VPFX_JAC)[	(  	(  8 * 1 )
 + 0 )
] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  DELTA_Z * 	(  DELTA_Z * 	(  DELTA_Z * DELTA_Z )
 )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * 	(  DELTAT * 	(  DELTAT * DELTAT )
 )
 )
 )
;
}) * 	(  	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_simd_zero)[0] )
);
{
	__m256d   VPFX_r00  [1];
	double *  r00 = VPFX_r00 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((r00)[inner_var_G0] = ((JAC)[0])[inner_var_G0]);
}
}	__m256d   VPFX_r10  [1];
	double *  r10 = VPFX_r10 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((r10)[inner_var_G0] = ((JAC)[3])[inner_var_G0]);
}
}	__m256d   VPFX_r20  [1];
	double *  r20 = VPFX_r20 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((r20)[inner_var_G0] = ((JAC)[6])[inner_var_G0]);
}
}	__m256d   VPFX_r01  [1];
	double *  r01 = VPFX_r01 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((r01)[inner_var_G0] = ((JAC)[1])[inner_var_G0]);
}
}	__m256d   VPFX_r11  [1];
	double *  r11 = VPFX_r11 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((r11)[inner_var_G0] = ((JAC)[4])[inner_var_G0]);
}
}	__m256d   VPFX_r21  [1];
	double *  r21 = VPFX_r21 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((r21)[inner_var_G0] = ((JAC)[7])[inner_var_G0]);
}
}	__m256d   VPFX_r02  [1];
	double *  r02 = VPFX_r02 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((r02)[inner_var_G0] = ((JAC)[2])[inner_var_G0]);
}
}	__m256d   VPFX_r12  [1];
	double *  r12 = VPFX_r12 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((r12)[inner_var_G0] = ((JAC)[5])[inner_var_G0]);
}
}	__m256d   VPFX_r22  [1];
	double *  r22 = VPFX_r22 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((r22)[inner_var_G0] = ((JAC)[8])[inner_var_G0]);
}
}	__m256d   VPFX_jactmp  [1];
	double *  jactmp = VPFX_jactmp ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((jactmp)[inner_var_G0] = 	(  1 / 	(  	(  (r02)[inner_var_G0] * 	(  	(  -1.00000000000000000e+00 * 	(  (r11)[inner_var_G0] * (r20)[inner_var_G0] )
 )
 + 	(  (r10)[inner_var_G0] * (r21)[inner_var_G0] )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  (r01)[inner_var_G0] * 	(  	(  -1.00000000000000000e+00 * 	(  (r12)[inner_var_G0] * (r20)[inner_var_G0] )
 )
 + 	(  (r10)[inner_var_G0] * (r22)[inner_var_G0] )
 )
 )
 )
 + 	(  (r00)[inner_var_G0] * 	(  	(  -1.00000000000000000e+00 * 	(  (r12)[inner_var_G0] * (r21)[inner_var_G0] )
 )
 + 	(  (r11)[inner_var_G0] * (r22)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}((VPFX_IJAC)[	(  	(  0 * 1 )
 + 0 )
] = 	(  (VPFX_jactmp)[0] * 	(  	(  -1.00000000000000000e+00 * 	(  (VPFX_r12)[0] * (VPFX_r21)[0] )
 )
 + 	(  (VPFX_r11)[0] * (VPFX_r22)[0] )
 )
 )
);
((VPFX_IJAC)[	(  	(  3 * 1 )
 + 0 )
] = 	(  (VPFX_jactmp)[0] * 	(  	(  (VPFX_r12)[0] * (VPFX_r20)[0] )
 + 	(  -1.00000000000000000e+00 * 	(  (VPFX_r10)[0] * (VPFX_r22)[0] )
 )
 )
 )
);
((VPFX_IJAC)[	(  	(  6 * 1 )
 + 0 )
] = 	(  (VPFX_jactmp)[0] * 	(  	(  -1.00000000000000000e+00 * 	(  (VPFX_r11)[0] * (VPFX_r20)[0] )
 )
 + 	(  (VPFX_r10)[0] * (VPFX_r21)[0] )
 )
 )
);
((VPFX_IJAC)[	(  	(  1 * 1 )
 + 0 )
] = 	(  (VPFX_jactmp)[0] * 	(  	(  (VPFX_r02)[0] * (VPFX_r21)[0] )
 + 	(  -1.00000000000000000e+00 * 	(  (VPFX_r01)[0] * (VPFX_r22)[0] )
 )
 )
 )
);
((VPFX_IJAC)[	(  	(  4 * 1 )
 + 0 )
] = 	(  (VPFX_jactmp)[0] * 	(  	(  -1.00000000000000000e+00 * 	(  (VPFX_r02)[0] * (VPFX_r20)[0] )
 )
 + 	(  (VPFX_r00)[0] * (VPFX_r22)[0] )
 )
 )
);
((VPFX_IJAC)[	(  	(  7 * 1 )
 + 0 )
] = 	(  (VPFX_jactmp)[0] * 	(  	(  (VPFX_r01)[0] * (VPFX_r20)[0] )
 + 	(  -1.00000000000000000e+00 * 	(  (VPFX_r00)[0] * (VPFX_r21)[0] )
 )
 )
 )
);
((VPFX_IJAC)[	(  	(  2 * 1 )
 + 0 )
] = 	(  (VPFX_jactmp)[0] * 	(  	(  -1.00000000000000000e+00 * 	(  (VPFX_r02)[0] * (VPFX_r11)[0] )
 )
 + 	(  (VPFX_r01)[0] * (VPFX_r12)[0] )
 )
 )
);
((VPFX_IJAC)[	(  	(  5 * 1 )
 + 0 )
] = 	(  (VPFX_jactmp)[0] * 	(  	(  (VPFX_r02)[0] * (VPFX_r10)[0] )
 + 	(  -1.00000000000000000e+00 * 	(  (VPFX_r00)[0] * (VPFX_r12)[0] )
 )
 )
 )
);
((VPFX_IJAC)[	(  	(  8 * 1 )
 + 0 )
] = 	(  (VPFX_jactmp)[0] * 	(  	(  -1.00000000000000000e+00 * 	(  (VPFX_r01)[0] * (VPFX_r10)[0] )
 )
 + 	(  (VPFX_r00)[0] * (VPFX_r11)[0] )
 )
 )
);
}((VPFX_L_RES)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_IJAC)[	(  	(  0 * 1 )
 + 0 )
] * (VPFX_RES)[	(  	(  0 * 1 )
 + 0 )
] )
 + 	(  	(  (VPFX_IJAC)[	(  	(  1 * 1 )
 + 0 )
] * (VPFX_RES)[	(  	(  1 * 1 )
 + 0 )
] )
 + 	(  (VPFX_IJAC)[	(  	(  2 * 1 )
 + 0 )
] * (VPFX_RES)[	(  	(  2 * 1 )
 + 0 )
] )
 )
 )
);
((VPFX_L_RES)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_IJAC)[	(  	(  3 * 1 )
 + 0 )
] * (VPFX_RES)[	(  	(  0 * 1 )
 + 0 )
] )
 + 	(  	(  (VPFX_IJAC)[	(  	(  4 * 1 )
 + 0 )
] * (VPFX_RES)[	(  	(  1 * 1 )
 + 0 )
] )
 + 	(  (VPFX_IJAC)[	(  	(  5 * 1 )
 + 0 )
] * (VPFX_RES)[	(  	(  2 * 1 )
 + 0 )
] )
 )
 )
);
((VPFX_L_RES)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_IJAC)[	(  	(  6 * 1 )
 + 0 )
] * (VPFX_RES)[	(  	(  0 * 1 )
 + 0 )
] )
 + 	(  	(  (VPFX_IJAC)[	(  	(  7 * 1 )
 + 0 )
] * (VPFX_RES)[	(  	(  1 * 1 )
 + 0 )
] )
 + 	(  (VPFX_IJAC)[	(  	(  8 * 1 )
 + 0 )
] * (VPFX_RES)[	(  	(  2 * 1 )
 + 0 )
] )
 )
 )
);
((VPFX_X2)[0] = 	(  (VPFX_X2)[0] - (VPFX_L_RES)[	(  	(  0 * 1 )
 + 0 )
] )
);
((VPFX_Y2)[0] = 	(  (VPFX_Y2)[0] - (VPFX_L_RES)[	(  	(  1 * 1 )
 + 0 )
] )
);
((VPFX_Z2)[0] = 	(  (VPFX_Z2)[0] - (VPFX_L_RES)[	(  	(  2 * 1 )
 + 0 )
] )
);
}}
}}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((local_particle_head)[	(  g + inner_var_G0 )
])[0] = 	(  (X2)[inner_var_G0] + 5.00000000000000000e-01 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((local_particle_head)[	(  g + inner_var_G0 )
])[1] = 	(  (Y2)[inner_var_G0] + 5.00000000000000000e-01 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((local_particle_head)[	(  g + inner_var_G0 )
])[2] = 	(  (Z2)[inner_var_G0] + 5.00000000000000000e-01 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((local_particle_head)[	(  g + inner_var_G0 )
])[3] = 	(  	(  (X2)[inner_var_G0] - (xx1)[inner_var_G0] )
 / Deltat )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((local_particle_head)[	(  g + inner_var_G0 )
])[4] = 	(  	(  (Y2)[inner_var_G0] - (xy1)[inner_var_G0] )
 / Deltat )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((local_particle_head)[	(  g + inner_var_G0 )
])[5] = 	(  	(  (Z2)[inner_var_G0] - (xz1)[inner_var_G0] )
 / Deltat )
);
}
}{
{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
	__m256d   VPFX_Jx  [1];
	double *  Jx = VPFX_Jx ;

	__m256d   VPFX_Jy  [1];
	double *  Jy = VPFX_Jy ;

	__m256d   VPFX_Jz  [1];
	double *  Jz = VPFX_Jz ;

((VPFX_Jx)[0] = 	(  grid_geo_x * 	(  	(  (VPFX_if1_x2)[	(  	(  xyzx * 1 )
 + 0 )
] - (VPFX_if1_x1)[	(  	(  xyzx * 1 )
 + 0 )
] )
 * 	(  (VPFX_f0_y1)[	(  	(  xyzy * 1 )
 + 0 )
] * (VPFX_f0_z1)[	(  	(  xyzz * 1 )
 + 0 )
] )
 )
 )
);
((VPFX_Jy)[0] = 	(  grid_geo_y * 	(  	(  (VPFX_if1_y2)[	(  	(  xyzy * 1 )
 + 0 )
] - (VPFX_if1_y1)[	(  	(  xyzy * 1 )
 + 0 )
] )
 * 	(  (VPFX_f0_x2)[	(  	(  xyzx * 1 )
 + 0 )
] * (VPFX_f0_z1)[	(  	(  xyzz * 1 )
 + 0 )
] )
 )
 )
);
((VPFX_Jz)[0] = 	(  grid_geo_z * 	(  	(  (VPFX_if1_z2)[	(  	(  xyzz * 1 )
 + 0 )
] - (VPFX_if1_z1)[	(  	(  xyzz * 1 )
 + 0 )
] )
 * 	(  (VPFX_f0_x2)[	(  	(  xyzx * 1 )
 + 0 )
] * (VPFX_f0_y2)[	(  	(  xyzy * 1 )
 + 0 )
] )
 )
 )
);
((shJ0)[	(  	(  3 * allidx )
 + 0 )
] = 	(  (shJ0)[	(  	(  3 * allidx )
 + 0 )
] + 	(  	(  Tori_X0 / 	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 )
 * 	(  Charge0 * 	(  (Jx)[0] + 	(  (Jx)[1] + 	(  (Jx)[2] + (Jx)[3] )
 )
 )
 )
 )
 )
);
((shJ0)[	(  	(  3 * allidx )
 + 1 )
] = 	(  (shJ0)[	(  	(  3 * allidx )
 + 1 )
] + 	(  	(  	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 / Tori_X0 )
 * 	(  Charge0 * 	(  (Jy)[0] + 	(  (Jy)[1] + 	(  (Jy)[2] + (Jy)[3] )
 )
 )
 )
 )
 )
);
((shJ0)[	(  	(  3 * allidx )
 + 2 )
] = 	(  (shJ0)[	(  	(  3 * allidx )
 + 2 )
] + 	(  	(  Tori_X0 / 	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 )
 * 	(  Charge0 * 	(  (Jz)[0] + 	(  (Jz)[1] + 	(  (Jz)[2] + (Jz)[3] )
 )
 )
 )
 )
 )
);
}}
}}}
}}}
}}}{
}}
	for (0 ; 	(  g < load0 )
 ; (g = 	(  g + 1 )
))
	{
	double   a_f  [	(  1 * 3 )
];
{
	double  vx0 = ((local_particle_head)[g])[3] ;

	double  vy0 = ((local_particle_head)[g])[4] ;

	double  vz0 = ((local_particle_head)[g])[5] ;

	double  xx1 = 	(  ((local_particle_head)[g])[0] - 5.00000000000000000e-01 )
 ;

	double  xy1 = 	(  ((local_particle_head)[g])[1] - 5.00000000000000000e-01 )
 ;

	double  xz1 = 	(  ((local_particle_head)[g])[2] - 5.00000000000000000e-01 )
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
] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 , 2 )
 )
);
((f1_x0)[	(  0 + ixx0 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
);
((if1_x0)[	(  0 + ixx0 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 , 2 )
 )
 )
);
((f0_x0)[	(  1 + ixx0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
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
] = 	(  	(  2.50000000000000000e-01 * 	pow ( rx0 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + 	pow ( rx0 , 2 )
 )
 )
 )
 )
);
((f0_x0)[	(  2 + ixx0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + 	pow ( rx0 , 2 )
 )
 )
 )
);
((f1_x0)[	(  2 + ixx0 )
] = 	(  5.00000000000000000e-01 * rx0 )
);
((if1_x0)[	(  2 + ixx0 )
] = 	(  2.50000000000000000e-01 * 	pow ( rx0 , 2 )
 )
);
((f0_x0)[	(  3 + ixx0 )
] = 	(  2.50000000000000000e-01 * 	pow ( rx0 , 2 )
 )
);
((f0_y0)[	(  0 + ixy0 )
] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 , 2 )
 )
);
((f1_y0)[	(  0 + ixy0 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
);
((if1_y0)[	(  0 + ixy0 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 , 2 )
 )
 )
);
((f0_y0)[	(  1 + ixy0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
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
] = 	(  	(  2.50000000000000000e-01 * 	pow ( ry0 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + 	pow ( ry0 , 2 )
 )
 )
 )
 )
);
((f0_y0)[	(  2 + ixy0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + 	pow ( ry0 , 2 )
 )
 )
 )
);
((f1_y0)[	(  2 + ixy0 )
] = 	(  5.00000000000000000e-01 * ry0 )
);
((if1_y0)[	(  2 + ixy0 )
] = 	(  2.50000000000000000e-01 * 	pow ( ry0 , 2 )
 )
);
((f0_y0)[	(  3 + ixy0 )
] = 	(  2.50000000000000000e-01 * 	pow ( ry0 , 2 )
 )
);
((f0_z0)[	(  0 + ixz0 )
] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 , 2 )
 )
);
((f1_z0)[	(  0 + ixz0 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
);
((if1_z0)[	(  0 + ixz0 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 , 2 )
 )
 )
);
((f0_z0)[	(  1 + ixz0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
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
] = 	(  	(  2.50000000000000000e-01 * 	pow ( rz0 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + 	pow ( rz0 , 2 )
 )
 )
 )
 )
);
((f0_z0)[	(  2 + ixz0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + 	pow ( rz0 , 2 )
 )
 )
 )
);
((f1_z0)[	(  2 + ixz0 )
] = 	(  5.00000000000000000e-01 * rz0 )
);
((if1_z0)[	(  2 + ixz0 )
] = 	(  2.50000000000000000e-01 * 	pow ( rz0 , 2 )
 )
);
((f0_z0)[	(  3 + ixz0 )
] = 	(  2.50000000000000000e-01 * 	pow ( rz0 , 2 )
 )
);
((f0_x1)[	(  0 + ixx1 )
] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 , 2 )
 )
);
((f1_x1)[	(  0 + ixx1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((if1_x1)[	(  0 + ixx1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 , 2 )
 )
 )
);
((f0_x1)[	(  1 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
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
] = 	(  	(  2.50000000000000000e-01 * 	pow ( rx1 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + 	pow ( rx1 , 2 )
 )
 )
 )
 )
);
((f0_x1)[	(  2 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + 	pow ( rx1 , 2 )
 )
 )
 )
);
((f1_x1)[	(  2 + ixx1 )
] = 	(  5.00000000000000000e-01 * rx1 )
);
((if1_x1)[	(  2 + ixx1 )
] = 	(  2.50000000000000000e-01 * 	pow ( rx1 , 2 )
 )
);
((f0_x1)[	(  3 + ixx1 )
] = 	(  2.50000000000000000e-01 * 	pow ( rx1 , 2 )
 )
);
((f0_y1)[	(  0 + ixy1 )
] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 , 2 )
 )
);
((f1_y1)[	(  0 + ixy1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((if1_y1)[	(  0 + ixy1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 , 2 )
 )
 )
);
((f0_y1)[	(  1 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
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
] = 	(  	(  2.50000000000000000e-01 * 	pow ( ry1 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + 	pow ( ry1 , 2 )
 )
 )
 )
 )
);
((f0_y1)[	(  2 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + 	pow ( ry1 , 2 )
 )
 )
 )
);
((f1_y1)[	(  2 + ixy1 )
] = 	(  5.00000000000000000e-01 * ry1 )
);
((if1_y1)[	(  2 + ixy1 )
] = 	(  2.50000000000000000e-01 * 	pow ( ry1 , 2 )
 )
);
((f0_y1)[	(  3 + ixy1 )
] = 	(  2.50000000000000000e-01 * 	pow ( ry1 , 2 )
 )
);
((f0_z1)[	(  0 + ixz1 )
] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 , 2 )
 )
);
((f1_z1)[	(  0 + ixz1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((if1_z1)[	(  0 + ixz1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 , 2 )
 )
 )
);
((f0_z1)[	(  1 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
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
] = 	(  	(  2.50000000000000000e-01 * 	pow ( rz1 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + 	pow ( rz1 , 2 )
 )
 )
 )
 )
);
((f0_z1)[	(  2 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + 	pow ( rz1 , 2 )
 )
 )
 )
);
((f1_z1)[	(  2 + ixz1 )
] = 	(  5.00000000000000000e-01 * rz1 )
);
((if1_z1)[	(  2 + ixz1 )
] = 	(  2.50000000000000000e-01 * 	pow ( rz1 , 2 )
 )
);
((f0_z1)[	(  3 + ixz1 )
] = 	(  2.50000000000000000e-01 * 	pow ( rz1 , 2 )
 )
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
 + 	(  	(  Charge * 	(  	pow ( DELTAT , -1 )
 * 	(  B0z_intyX1Y0Z0Y1 + 	(  -1.00000000000000000e+00 * B0y_intzX1Y1Z0Z1 )
 )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  -2.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 , 2 )
 )
 )
 )
 )
 )
 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 , 2 )
 )
 )
 )
 )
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
 + 	(  	(  Charge * 	(  	pow ( DELTAT , -1 )
 * B0x_intzX1Y1Z0Z1 )
 )
 + 	(  Mass * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 , 2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 , 2 )
 )
 )
 )
 )
 )
 )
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
 + 	(  Mass * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 , 2 )
 )
 )
 )
 )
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
] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 , 2 )
 )
);
((f1_x1)[	(  0 + ixx1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((if1_x1)[	(  0 + ixx1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 , 2 )
 )
 )
);
((f0_x1)[	(  1 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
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
] = 	(  	(  2.50000000000000000e-01 * 	pow ( rx1 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + 	pow ( rx1 , 2 )
 )
 )
 )
 )
);
((f0_x1)[	(  2 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + 	pow ( rx1 , 2 )
 )
 )
 )
);
((f1_x1)[	(  2 + ixx1 )
] = 	(  5.00000000000000000e-01 * rx1 )
);
((if1_x1)[	(  2 + ixx1 )
] = 	(  2.50000000000000000e-01 * 	pow ( rx1 , 2 )
 )
);
((f0_x1)[	(  3 + ixx1 )
] = 	(  2.50000000000000000e-01 * 	pow ( rx1 , 2 )
 )
);
((f0_y1)[	(  0 + ixy1 )
] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 , 2 )
 )
);
((f1_y1)[	(  0 + ixy1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((if1_y1)[	(  0 + ixy1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 , 2 )
 )
 )
);
((f0_y1)[	(  1 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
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
] = 	(  	(  2.50000000000000000e-01 * 	pow ( ry1 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + 	pow ( ry1 , 2 )
 )
 )
 )
 )
);
((f0_y1)[	(  2 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + 	pow ( ry1 , 2 )
 )
 )
 )
);
((f1_y1)[	(  2 + ixy1 )
] = 	(  5.00000000000000000e-01 * ry1 )
);
((if1_y1)[	(  2 + ixy1 )
] = 	(  2.50000000000000000e-01 * 	pow ( ry1 , 2 )
 )
);
((f0_y1)[	(  3 + ixy1 )
] = 	(  2.50000000000000000e-01 * 	pow ( ry1 , 2 )
 )
);
((f0_z1)[	(  0 + ixz1 )
] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 , 2 )
 )
);
((f1_z1)[	(  0 + ixz1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((if1_z1)[	(  0 + ixz1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 , 2 )
 )
 )
);
((f0_z1)[	(  1 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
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
] = 	(  	(  2.50000000000000000e-01 * 	pow ( rz1 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + 	pow ( rz1 , 2 )
 )
 )
 )
 )
);
((f0_z1)[	(  2 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + 	pow ( rz1 , 2 )
 )
 )
 )
);
((f1_z1)[	(  2 + ixz1 )
] = 	(  5.00000000000000000e-01 * rz1 )
);
((if1_z1)[	(  2 + ixz1 )
] = 	(  2.50000000000000000e-01 * 	pow ( rz1 , 2 )
 )
);
((f0_z1)[	(  3 + ixz1 )
] = 	(  2.50000000000000000e-01 * 	pow ( rz1 , 2 )
 )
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

(RPL00 = 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
);
(RPL10 = 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
);
(RPL20 = 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * RPL10 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 , 0.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * RPL10 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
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

(f0_0x2_nv_bac = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 , 2 )
 )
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

(if1_0x2_nv_bac = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 , 2 )
 )
 )
);
	double  f0_1x2_nv_bac ;

(f0_1x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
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

(if1_1x2_nv_bac = 	(  	(  2.50000000000000000e-01 * 	pow ( rx2 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + 	pow ( rx2 , 2 )
 )
 )
 )
 )
);
	double  f0_2x2_nv_bac ;

(f0_2x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + 	pow ( rx2 , 2 )
 )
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

(if1_2x2_nv_bac = 	(  2.50000000000000000e-01 * 	pow ( rx2 , 2 )
 )
);
	double  f0_3x2_nv_bac ;

(f0_3x2_nv_bac = 	(  2.50000000000000000e-01 * 	pow ( rx2 , 2 )
 )
);
	double  df0_3x2_nv_bac ;

(df0_3x2_nv_bac = 	(  5.00000000000000000e-01 * rx2 )
);
	double  f0_0y2_nv_bac ;

(f0_0y2_nv_bac = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 , 2 )
 )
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

(if1_0y2_nv_bac = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 , 2 )
 )
 )
);
	double  f0_1y2_nv_bac ;

(f0_1y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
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

(if1_1y2_nv_bac = 	(  	(  2.50000000000000000e-01 * 	pow ( ry2 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + 	pow ( ry2 , 2 )
 )
 )
 )
 )
);
	double  f0_2y2_nv_bac ;

(f0_2y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + 	pow ( ry2 , 2 )
 )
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

(if1_2y2_nv_bac = 	(  2.50000000000000000e-01 * 	pow ( ry2 , 2 )
 )
);
	double  f0_3y2_nv_bac ;

(f0_3y2_nv_bac = 	(  2.50000000000000000e-01 * 	pow ( ry2 , 2 )
 )
);
	double  df0_3y2_nv_bac ;

(df0_3y2_nv_bac = 	(  5.00000000000000000e-01 * ry2 )
);
	double  f0_0z2_nv_bac ;

(f0_0z2_nv_bac = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 , 2 )
 )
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

(if1_0z2_nv_bac = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 , 2 )
 )
 )
);
	double  f0_1z2_nv_bac ;

(f0_1z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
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

(if1_1z2_nv_bac = 	(  	(  2.50000000000000000e-01 * 	pow ( rz2 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + 	pow ( rz2 , 2 )
 )
 )
 )
 )
);
	double  f0_2z2_nv_bac ;

(f0_2z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + 	pow ( rz2 , 2 )
 )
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

(if1_2z2_nv_bac = 	(  2.50000000000000000e-01 * 	pow ( rz2 , 2 )
 )
);
	double  f0_3z2_nv_bac ;

(f0_3z2_nv_bac = 	(  2.50000000000000000e-01 * 	pow ( rz2 , 2 )
 )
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
}((RES)[0] = 	(  	(  	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  2.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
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
}((RES)[1] = 	(  	(  	(  	(  -1.00000000000000000e+00 * 	(  Charge * 	(  	pow ( DELTAT , -1 )
 * B1z_intxX1Y1Z1X2 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 , 2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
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
}((RES)[2] = 	(  	(  	(  	(  Charge * 	(  	pow ( DELTAT , -1 )
 * 	(  B1y_intxX1Y1Z1X2 + 	(  -1.00000000000000000e+00 * B1x_intyX2Y1Z1Y2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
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

((JAC)[0] = 	(  	(  	(  2.50000000000000000e-01 * 	(  Mass * 	(  	(  	(  -2.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  RPL00 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  RPL00 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -2.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  2.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	pow ( DELTAT , -2 )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  	pow ( Tori_X0 , -2 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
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
}((JAC)[1] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Charge * 	(  	pow ( DELTAT , -1 )
 * B1z_intx_xX1Y1Z1X2 )
 )
 )
 + 	(  	(  5.00000000000000000e-01 * 	(  Mass * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  -2.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  RPL00 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -2.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  RPL00 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 )
 )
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
}((JAC)[2] = 	(  	(  	(  Charge * 	(  	pow ( DELTAT , -1 )
 * 	(  B1y_intx_xX1Y1Z1X2 + 	(  -1.00000000000000000e+00 * B1x_inty_xX2Y1Z1Y2 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  Mass * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  	(  -2.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  RPL00 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -2.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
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
}((JAC)[3] = 	(  	(  	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  RPL00 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -2.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + 	(  1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  RPL00 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 )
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
((JAC)[4] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( DELTA_Y , 4 )
 * 	(  	pow ( DELTAT , -4 )
 * 	(  	pow ( RPL00 , 4 )
 * 	(  	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -2.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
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
}((JAC)[5] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Charge * 	(  	pow ( DELTAT , -1 )
 * B1x_inty_yX2Y1Z1Y2 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -4 )
 * 	(  	pow ( RPL00 , 2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -2.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 )
 )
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
}((JAC)[6] = 	(  	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  RPL00 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -2.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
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
((JAC)[7] = 	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -4 )
 * 	(  	pow ( RPL00 , 2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -2.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 )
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
((JAC)[8] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( DELTA_Z , 4 )
 * 	(  	pow ( DELTAT , -4 )
 * 	(  	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -2.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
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
}}(((local_particle_head)[g])[0] = 	(  X2 + 5.00000000000000000e-01 )
);
(((local_particle_head)[g])[1] = 	(  Y2 + 5.00000000000000000e-01 )
);
(((local_particle_head)[g])[2] = 	(  Z2 + 5.00000000000000000e-01 )
);
(((local_particle_head)[g])[3] = 	(  	(  X2 - xx1 )
 / Deltat )
);
(((local_particle_head)[g])[4] = 	(  	(  Y2 - xy1 )
 / Deltat )
);
(((local_particle_head)[g])[5] = 	(  	(  Z2 - xz1 )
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
((shJ0)[	(  	(  3 * allidx )
 + 0 )
] = 	(  (shJ0)[	(  	(  3 * allidx )
 + 0 )
] + 	(  	(  Tori_X0 / 	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 )
 * 	(  Charge0 * Jx )
 )
 )
);
((shJ0)[	(  	(  3 * allidx )
 + 1 )
] = 	(  (shJ0)[	(  	(  3 * allidx )
 + 1 )
] + 	(  	(  	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 / Tori_X0 )
 * 	(  Charge0 * Jy )
 )
 )
);
((shJ0)[	(  	(  3 * allidx )
 + 2 )
] = 	(  (shJ0)[	(  	(  3 * allidx )
 + 2 )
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
}}}{
}}
}}}{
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
	long  Gll_P9918 ;

	for ((Gll_P9918 = 0) ; 	(  Gll_P9918 < 	(  3 * 5 )
 )
 ; (Gll_P9918 = 	(  Gll_P9918 + 1 )
))
	{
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
)[Gll_P9918] = (	(  shJ0 + total_idx )
)[Gll_P9918]);
}
}}
}}
}}
}
	}else{
		0;

	 }

}(cur_frame_num = 	(  cur_frame_num + -1 )
);
	goto 	* ( (call_stack_pointer)[cur_frame_num] )
;
	beg_prog:

0;
{
	long  l1 ;

	for ((l1 = 0) ; 	(  l1 < cu_load )
 ; (l1 = 	(  l1 + 1 )
))
	{
(load0 = 1);
(use_local_particle_position = 1);
(particle_head_general = 	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
);
(new_load = load0);
(call_sort = 0);
(global_idy_tmp = __idy);

	 call_stack_pointer[cur_frame_num]=&&LAB_TMP1;
(cur_frame_num = 	(  cur_frame_num + 1 )
);
	goto core_fun;

	LAB_TMP1:

0;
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
(load0 = new_load_tmp);
(call_sort = 0);
(particle_head_general = 	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
);
(new_load = load0);
(global_idy_tmp = __idy);

	 call_stack_pointer[cur_frame_num]=&&LAB_TMP2;
(cur_frame_num = 	(  cur_frame_num + 1 )
);
	goto core_fun;

	LAB_TMP2:

0;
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
#define IDX_LOCAL_XLEN 1
void  openmp_geo_rel_1st_bwd_scmc_kernel (double *  inoutput ,int *  xyzw ,double *  cu_cache ,int *  cu_xyzw ,int *  xoffset ,int *  yoffset ,int *  zoffset ,double *  fieldE ,double *  fieldB ,double *  fieldB1 ,double *  FoutJ ,long  XLEN ,long  YLEN ,long  ZLEN ,int  ovlp ,long  numvec ,int  num_ele ,long  grid_cache_len ,long  cu_cache_length ,double  DELTA_X ,double  DELTA_Y ,double  DELTA_Z ,double  Mass0 ,double  Charge0 ,double  Deltat ,double  Tori_X0 ,double  Solve_Err ,long  scmc_internal_g_idy ,long  scmc_internal_g_ylen ){
	const long  pscmc_compute_unit_id = 	omp_get_thread_num (  )
 ;

	const long  pscmc_num_compute_units = 	omp_get_num_threads (  )
 ;

	const long  __idx = 0 ;

	const long  __idy = scmc_internal_g_idy ;

	const long  __xlen = 1 ;

	const long  __ylen = scmc_internal_g_ylen ;

	const long  __global_idx = 	(  __idx + 	(  __idy * __xlen )
 )
 ;

	void *   call_stack_pointer  [4];
	int  cur_frame_num = 0 ;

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

	double   shB0  [375];
	double   shB1  [375];
	double   shE0  [375];
	double   shJ0  [375];
	double *  particle_head_general ;

	int  load0 ;

	int  new_load ;

	int  global_idy_tmp ;

	goto beg_prog;
	core_fun:

{
	int  __idy = global_idy_tmp ;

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

	int  Midx = ((use_local_particle_position)?(	floor ( (particle_head_general)[0] )
):(mdx)) ;

	int  Midy = ((use_local_particle_position)?(	floor ( (particle_head_general)[1] )
):(mdy)) ;

	int  Midz = ((use_local_particle_position)?(	floor ( (particle_head_general)[2] )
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
	long  MYGEN129 = 0 ;

	for (0 ; 	(  MYGEN129 < 	(  3 * 5 )
 )
 ; (MYGEN129 = 	(  MYGEN129 + __xlen )
))
	{
	int  ridx = 	(  MYGEN129 + __idx )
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
	long  MYGEN131 = 0 ;

	for (0 ; 	(  MYGEN131 < 	(  3 * 5 )
 )
 ; (MYGEN131 = 	(  MYGEN131 + __xlen )
))
	{
	int  ridx = 	(  MYGEN131 + __idx )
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
	long  MYGEN133 = 0 ;

	for (0 ; 	(  MYGEN133 < 	(  3 * 5 )
 )
 ; (MYGEN133 = 	(  MYGEN133 + __xlen )
))
	{
	int  ridx = 	(  MYGEN133 + __idx )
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
	long  MYGEN135 = 0 ;

	for (0 ; 	(  MYGEN135 < 	(  3 * 5 )
 )
 ; (MYGEN135 = 	(  MYGEN135 + __xlen )
))
	{
	int  ridx = 	(  MYGEN135 + __idx )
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

	double (*local_particle_head)[6];
(local_particle_head = particle_head_general);
{
{
	long  g ;

	for ((g = 0) ; 	(  g < 	(  load0 - 	(  4 - 1 )
 )
 )
 ; (g = 	(  g + 4 )
))
	{
	__m256d   VPFX_a_f  [	(  1 * 3 )
];
	double  (* a_f ) [4];
(a_f = VPFX_a_f);
{
	__m256d   VPFX_vx0  [1];
	double *  vx0 = VPFX_vx0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((vx0)[inner_var_G0] = ((local_particle_head)[	(  g + inner_var_G0 )
])[3]);
}
}	__m256d   VPFX_vy0  [1];
	double *  vy0 = VPFX_vy0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((vy0)[inner_var_G0] = ((local_particle_head)[	(  g + inner_var_G0 )
])[4]);
}
}	__m256d   VPFX_vz0  [1];
	double *  vz0 = VPFX_vz0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((vz0)[inner_var_G0] = ((local_particle_head)[	(  g + inner_var_G0 )
])[5]);
}
}	__m256d   VPFX_xx1  [1];
	double *  xx1 = VPFX_xx1 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((xx1)[inner_var_G0] = 	(  ((local_particle_head)[	(  g + inner_var_G0 )
])[0] - 5.00000000000000000e-01 )
);
}
}	__m256d   VPFX_xy1  [1];
	double *  xy1 = VPFX_xy1 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((xy1)[inner_var_G0] = 	(  ((local_particle_head)[	(  g + inner_var_G0 )
])[1] - 5.00000000000000000e-01 )
);
}
}	__m256d   VPFX_xz1  [1];
	double *  xz1 = VPFX_xz1 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((xz1)[inner_var_G0] = 	(  ((local_particle_head)[	(  g + inner_var_G0 )
])[2] - 5.00000000000000000e-01 )
);
}
}	__m256d   VPFX_xx0  [1];
	double *  xx0 = VPFX_xx0 ;

((VPFX_xx0)[0] = 	(  (VPFX_xx1)[0] - 	(  Deltat * (VPFX_vx0)[0] )
 )
);
	__m256d   VPFX_xy0  [1];
	double *  xy0 = VPFX_xy0 ;

((VPFX_xy0)[0] = 	(  (VPFX_xy1)[0] - 	(  Deltat * (VPFX_vy0)[0] )
 )
);
	__m256d   VPFX_xz0  [1];
	double *  xz0 = VPFX_xz0 ;

((VPFX_xz0)[0] = 	(  (VPFX_xz1)[0] - 	(  Deltat * (VPFX_vz0)[0] )
 )
);
	__m256d   VPFX_Midx0  [1];
	double *  Midx0 = VPFX_Midx0 ;

((VPFX_Midx0)[0] = 	_mm256_floor_pd ( (VPFX_xx0)[0] )
);
	__m256d   VPFX_Midy0  [1];
	double *  Midy0 = VPFX_Midy0 ;

((VPFX_Midy0)[0] = 	_mm256_floor_pd ( (VPFX_xy0)[0] )
);
	__m256d   VPFX_Midz0  [1];
	double *  Midz0 = VPFX_Midz0 ;

((VPFX_Midz0)[0] = 	_mm256_floor_pd ( (VPFX_xz0)[0] )
);
	__m256d   VPFX_Midx1  [1];
	double *  Midx1 = VPFX_Midx1 ;

((VPFX_Midx1)[0] = 	_mm256_floor_pd ( (VPFX_xx1)[0] )
);
	__m256d   VPFX_Midy1  [1];
	double *  Midy1 = VPFX_Midy1 ;

((VPFX_Midy1)[0] = 	_mm256_floor_pd ( (VPFX_xy1)[0] )
);
	__m256d   VPFX_Midz1  [1];
	double *  Midz1 = VPFX_Midz1 ;

((VPFX_Midz1)[0] = 	_mm256_floor_pd ( (VPFX_xz1)[0] )
);
	__m256d   VPFX_rx0  [1];
	double *  rx0 = VPFX_rx0 ;

((VPFX_rx0)[0] = 	(  (VPFX_xx0)[0] - (VPFX_Midx0)[0] )
);
	__m256d   VPFX_ry0  [1];
	double *  ry0 = VPFX_ry0 ;

((VPFX_ry0)[0] = 	(  (VPFX_xy0)[0] - (VPFX_Midy0)[0] )
);
	__m256d   VPFX_rz0  [1];
	double *  rz0 = VPFX_rz0 ;

((VPFX_rz0)[0] = 	(  (VPFX_xz0)[0] - (VPFX_Midz0)[0] )
);
	__m256d   VPFX_rx1  [1];
	double *  rx1 = VPFX_rx1 ;

((VPFX_rx1)[0] = 	(  (VPFX_xx1)[0] - (VPFX_Midx1)[0] )
);
	__m256d   VPFX_ry1  [1];
	double *  ry1 = VPFX_ry1 ;

((VPFX_ry1)[0] = 	(  (VPFX_xy1)[0] - (VPFX_Midy1)[0] )
);
	__m256d   VPFX_rz1  [1];
	double *  rz1 = VPFX_rz1 ;

((VPFX_rz1)[0] = 	(  (VPFX_xz1)[0] - (VPFX_Midz1)[0] )
);
	__m256d   VPFX_X0  [1];
	double *  X0 = VPFX_X0 ;

((VPFX_X0)[0] = (VPFX_xx0)[0]);
	__m256d   VPFX_X1  [1];
	double *  X1 = VPFX_X1 ;

((VPFX_X1)[0] = (VPFX_xx1)[0]);
	__m256d   VPFX_Y0  [1];
	double *  Y0 = VPFX_Y0 ;

((VPFX_Y0)[0] = (VPFX_xy0)[0]);
	__m256d   VPFX_Y1  [1];
	double *  Y1 = VPFX_Y1 ;

((VPFX_Y1)[0] = (VPFX_xy1)[0]);
	__m256d   VPFX_Z0  [1];
	double *  Z0 = VPFX_Z0 ;

((VPFX_Z0)[0] = (VPFX_xz0)[0]);
	__m256d   VPFX_Z1  [1];
	double *  Z1 = VPFX_Z1 ;

((VPFX_Z1)[0] = (VPFX_xz1)[0]);
	__m256d   VPFX_f0_x0  [5];
	double  (* f0_x0 ) [4];
(f0_x0 = VPFX_f0_x0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x0)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f1_x0  [5];
	double  (* f1_x0 ) [4];
(f1_x0 = VPFX_f1_x0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x0)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_if1_x0  [5];
	double  (* if1_x0 ) [4];
(if1_x0 = VPFX_if1_x0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x0)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f0_y0  [5];
	double  (* f0_y0 ) [4];
(f0_y0 = VPFX_f0_y0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y0)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f1_y0  [5];
	double  (* f1_y0 ) [4];
(f1_y0 = VPFX_f1_y0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y0)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_if1_y0  [5];
	double  (* if1_y0 ) [4];
(if1_y0 = VPFX_if1_y0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y0)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f0_z0  [5];
	double  (* f0_z0 ) [4];
(f0_z0 = VPFX_f0_z0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z0)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f1_z0  [5];
	double  (* f1_z0 ) [4];
(f1_z0 = VPFX_f1_z0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z0)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_if1_z0  [5];
	double  (* if1_z0 ) [4];
(if1_z0 = VPFX_if1_z0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z0)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f0_x1  [5];
	double  (* f0_x1 ) [4];
(f0_x1 = VPFX_f0_x1);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x1)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f1_x1  [5];
	double  (* f1_x1 ) [4];
(f1_x1 = VPFX_f1_x1);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x1)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_if1_x1  [5];
	double  (* if1_x1 ) [4];
(if1_x1 = VPFX_if1_x1);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f0_y1  [5];
	double  (* f0_y1 ) [4];
(f0_y1 = VPFX_f0_y1);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y1)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f1_y1  [5];
	double  (* f1_y1 ) [4];
(f1_y1 = VPFX_f1_y1);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y1)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_if1_y1  [5];
	double  (* if1_y1 ) [4];
(if1_y1 = VPFX_if1_y1);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f0_z1  [5];
	double  (* f0_z1 ) [4];
(f0_z1 = VPFX_f0_z1);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z1)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f1_z1  [5];
	double  (* f1_z1 ) [4];
(f1_z1 = VPFX_f1_z1);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z1)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_if1_z1  [5];
	double  (* if1_z1 ) [4];
(if1_z1 = VPFX_if1_z1);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[i])[inner_var_G0] = 0);
}
}}}
}	__m256i   VPFX_ixx0  [1];
	int *  ixx0 = VPFX_ixx0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixx0)[inner_var_G0] = ((	(  (xx0)[inner_var_G0] >= Midx )
)?(1):(0)));
}
}	__m256i   VPFX_ixy0  [1];
	int *  ixy0 = VPFX_ixy0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixy0)[inner_var_G0] = ((	(  (xy0)[inner_var_G0] >= Midy )
)?(1):(0)));
}
}	__m256i   VPFX_ixz0  [1];
	int *  ixz0 = VPFX_ixz0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixz0)[inner_var_G0] = ((	(  (xz0)[inner_var_G0] >= Midz )
)?(1):(0)));
}
}	__m256i   VPFX_ixx1  [1];
	int *  ixx1 = VPFX_ixx1 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixx1)[inner_var_G0] = ((	(  (xx1)[inner_var_G0] >= Midx )
)?(1):(0)));
}
}	__m256i   VPFX_ixy1  [1];
	int *  ixy1 = VPFX_ixy1 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixy1)[inner_var_G0] = ((	(  (xy1)[inner_var_G0] >= Midy )
)?(1):(0)));
}
}	__m256i   VPFX_ixz1  [1];
	int *  ixz1 = VPFX_ixz1 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixz1)[inner_var_G0] = ((	(  (xz1)[inner_var_G0] >= Midz )
)?(1):(0)));
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x0)[0])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x0)[1])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y0)[0])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y0)[1])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z0)[0])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z0)[1])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[0])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[1])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[0])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[1])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[0])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[1])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x0)[	(  0 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx0)[inner_var_G0] )
 )
 , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x0)[	(  0 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx0)[inner_var_G0] )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x0)[	(  0 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx0)[inner_var_G0] )
 )
 , 2 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x0)[	(  1 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx0)[inner_var_G0] )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx0)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x0)[	(  1 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx0)[inner_var_G0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx0)[inner_var_G0] )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x0)[	(  1 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	pow ( (rx0)[inner_var_G0] , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rx0)[inner_var_G0] )
 + 	pow ( (rx0)[inner_var_G0] , 2 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x0)[	(  2 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rx0)[inner_var_G0] )
 + 	pow ( (rx0)[inner_var_G0] , 2 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x0)[	(  2 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * (rx0)[inner_var_G0] )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x0)[	(  2 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rx0)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x0)[	(  3 + (ixx0)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rx0)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y0)[	(  0 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry0)[inner_var_G0] )
 )
 , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y0)[	(  0 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry0)[inner_var_G0] )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y0)[	(  0 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry0)[inner_var_G0] )
 )
 , 2 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y0)[	(  1 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry0)[inner_var_G0] )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry0)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y0)[	(  1 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry0)[inner_var_G0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry0)[inner_var_G0] )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y0)[	(  1 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	pow ( (ry0)[inner_var_G0] , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (ry0)[inner_var_G0] )
 + 	pow ( (ry0)[inner_var_G0] , 2 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y0)[	(  2 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (ry0)[inner_var_G0] )
 + 	pow ( (ry0)[inner_var_G0] , 2 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y0)[	(  2 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * (ry0)[inner_var_G0] )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y0)[	(  2 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (ry0)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y0)[	(  3 + (ixy0)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (ry0)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z0)[	(  0 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz0)[inner_var_G0] )
 )
 , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z0)[	(  0 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz0)[inner_var_G0] )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z0)[	(  0 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz0)[inner_var_G0] )
 )
 , 2 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z0)[	(  1 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz0)[inner_var_G0] )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz0)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z0)[	(  1 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz0)[inner_var_G0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz0)[inner_var_G0] )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z0)[	(  1 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	pow ( (rz0)[inner_var_G0] , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rz0)[inner_var_G0] )
 + 	pow ( (rz0)[inner_var_G0] , 2 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z0)[	(  2 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rz0)[inner_var_G0] )
 + 	pow ( (rz0)[inner_var_G0] , 2 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z0)[	(  2 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * (rz0)[inner_var_G0] )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z0)[	(  2 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rz0)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z0)[	(  3 + (ixz0)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rz0)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x1)[	(  0 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x1)[	(  0 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[	(  0 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 , 2 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x1)[	(  1 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x1)[	(  1 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[	(  1 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	pow ( (rx1)[inner_var_G0] , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rx1)[inner_var_G0] )
 + 	pow ( (rx1)[inner_var_G0] , 2 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x1)[	(  2 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rx1)[inner_var_G0] )
 + 	pow ( (rx1)[inner_var_G0] , 2 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x1)[	(  2 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * (rx1)[inner_var_G0] )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[	(  2 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rx1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x1)[	(  3 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rx1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y1)[	(  0 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y1)[	(  0 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[	(  0 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 , 2 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y1)[	(  1 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y1)[	(  1 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[	(  1 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	pow ( (ry1)[inner_var_G0] , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (ry1)[inner_var_G0] )
 + 	pow ( (ry1)[inner_var_G0] , 2 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y1)[	(  2 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (ry1)[inner_var_G0] )
 + 	pow ( (ry1)[inner_var_G0] , 2 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y1)[	(  2 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * (ry1)[inner_var_G0] )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[	(  2 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (ry1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y1)[	(  3 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (ry1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z1)[	(  0 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z1)[	(  0 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[	(  0 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 , 2 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z1)[	(  1 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z1)[	(  1 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[	(  1 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	pow ( (rz1)[inner_var_G0] , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rz1)[inner_var_G0] )
 + 	pow ( (rz1)[inner_var_G0] , 2 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z1)[	(  2 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rz1)[inner_var_G0] )
 + 	pow ( (rz1)[inner_var_G0] , 2 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z1)[	(  2 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * (rz1)[inner_var_G0] )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[	(  2 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rz1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z1)[	(  3 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rz1)[inner_var_G0] , 2 )
 )
);
}
}	__m256d   VPFX_Ex1  [1];
	double *  Ex1 = VPFX_Ex1 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shE0)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (VPFX_f1_x1)[	(  	(  xyzx * 1 )
 + 0 )
] * 	(  (VPFX_f0_y1)[	(  	(  xyzy * 1 )
 + 0 )
] * (VPFX_f0_z1)[	(  	(  xyzz * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((Ex1)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}	__m256d   VPFX_Ey1  [1];
	double *  Ey1 = VPFX_Ey1 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shE0)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (VPFX_f1_y1)[	(  	(  xyzy * 1 )
 + 0 )
] * 	(  (VPFX_f0_x1)[	(  	(  xyzx * 1 )
 + 0 )
] * (VPFX_f0_z1)[	(  	(  xyzz * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((Ey1)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}	__m256d   VPFX_Ez1  [1];
	double *  Ez1 = VPFX_Ez1 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shE0)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (VPFX_f1_z1)[	(  	(  xyzz * 1 )
 + 0 )
] * 	(  (VPFX_f0_x1)[	(  	(  xyzx * 1 )
 + 0 )
] * (VPFX_f0_y1)[	(  	(  xyzy * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((Ez1)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}	__m256d   VPFX_res_0  [1];
	double *  res_0 = VPFX_res_0 ;

	__m256d   VPFX_res_1  [1];
	double *  res_1 = VPFX_res_1 ;

	__m256d   VPFX_res_2  [1];
	double *  res_2 = VPFX_res_2 ;

((VPFX_res_0)[0] = 	(  	(  Charge * (VPFX_Ex1)[0] )
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  -2.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 )
 )
 )
 )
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
	__m256d   VPFX_B0z_intxX0Y1Z1X1  [1];
	double *  B0z_intxX0Y1Z1X1 = VPFX_B0z_intxX0Y1Z1X1 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB0)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (VPFX_f0_z1)[	(  	(  xyzz * 1 )
 + 0 )
] * 	(  	(  (VPFX_if1_x1)[	(  	(  xyzx * 1 )
 + 0 )
] - (VPFX_if1_x0)[	(  	(  xyzx * 1 )
 + 0 )
] )
 * (VPFX_f1_y1)[	(  	(  xyzy * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B0z_intxX0Y1Z1X1)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}((VPFX_res_1)[0] = 	(  	(  Charge * (VPFX_Ey1)[0] )
 + 	(  	(  -1.00000000000000000e+00 * 	(  Charge * 	(  ({
	(  1.00000000000000000e+00 / DELTAT )
;
}) * (VPFX_B0z_intxX0Y1Z1X1)[0] )
 )
 )
 + 	(  Mass * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 )
 )
 )
 )
 )
 )
 )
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
	__m256d   VPFX_B0y_intxX0Y1Z1X1  [1];
	double *  B0y_intxX0Y1Z1X1 = VPFX_B0y_intxX0Y1Z1X1 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB0)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (VPFX_f0_y1)[	(  	(  xyzy * 1 )
 + 0 )
] * 	(  	(  (VPFX_if1_x1)[	(  	(  xyzx * 1 )
 + 0 )
] - (VPFX_if1_x0)[	(  	(  xyzx * 1 )
 + 0 )
] )
 * (VPFX_f1_z1)[	(  	(  xyzz * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B0y_intxX0Y1Z1X1)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}	__m256d   VPFX_B0x_intyX0Y0Z1Y1  [1];
	double *  B0x_intyX0Y0Z1Y1 = VPFX_B0x_intyX0Y0Z1Y1 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB0)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (VPFX_f0_x0)[	(  	(  xyzx * 1 )
 + 0 )
] * 	(  	(  (VPFX_if1_y1)[	(  	(  xyzy * 1 )
 + 0 )
] - (VPFX_if1_y0)[	(  	(  xyzy * 1 )
 + 0 )
] )
 * (VPFX_f1_z1)[	(  	(  xyzz * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B0x_intyX0Y0Z1Y1)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}((VPFX_res_2)[0] = 	(  	(  Charge * (VPFX_Ez1)[0] )
 + 	(  	(  Charge * 	(  ({
	(  1.00000000000000000e+00 / DELTAT )
;
}) * 	(  	(  -1.00000000000000000e+00 * (VPFX_B0x_intyX0Y0Z1Y1)[0] )
 + (VPFX_B0y_intxX0Y1Z1X1)[0] )
 )
 )
 + 	(  Mass * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X0)[0] )
 + (VPFX_X1)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X0)[0] + (VPFX_X1)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y0)[0] )
 + (VPFX_Y1)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z0)[0] )
 + (VPFX_Z1)[0] )
 )
 )
 )
 )
 )
 )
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
}	__m256d   VPFX_X2  [1];
	double *  X2 = VPFX_X2 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((X2)[inner_var_G0] = 	(  	(  2 * (xx1)[inner_var_G0] )
 - (xx0)[inner_var_G0] )
);
}
}	__m256d   VPFX_Y2  [1];
	double *  Y2 = VPFX_Y2 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((Y2)[inner_var_G0] = 	(  	(  2 * (xy1)[inner_var_G0] )
 - (xy0)[inner_var_G0] )
);
}
}	__m256d   VPFX_Z2  [1];
	double *  Z2 = VPFX_Z2 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((Z2)[inner_var_G0] = 	(  	(  2 * (xz1)[inner_var_G0] )
 - (xz0)[inner_var_G0] )
);
}
}	__m256d   VPFX_f0_x2  [5];
	double  (* f0_x2 ) [4];
(f0_x2 = VPFX_f0_x2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f1_x2  [5];
	double  (* f1_x2 ) [4];
(f1_x2 = VPFX_f1_x2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_if1_x2  [5];
	double  (* if1_x2 ) [4];
(if1_x2 = VPFX_if1_x2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_df0_x2  [5];
	double  (* df0_x2 ) [4];
(df0_x2 = VPFX_df0_x2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((df0_x2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_dif1_x2  [5];
	double  (* dif1_x2 ) [4];
(dif1_x2 = VPFX_dif1_x2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((dif1_x2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f0_y2  [5];
	double  (* f0_y2 ) [4];
(f0_y2 = VPFX_f0_y2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f1_y2  [5];
	double  (* f1_y2 ) [4];
(f1_y2 = VPFX_f1_y2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_if1_y2  [5];
	double  (* if1_y2 ) [4];
(if1_y2 = VPFX_if1_y2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_df0_y2  [5];
	double  (* df0_y2 ) [4];
(df0_y2 = VPFX_df0_y2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((df0_y2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_dif1_y2  [5];
	double  (* dif1_y2 ) [4];
(dif1_y2 = VPFX_dif1_y2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((dif1_y2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f0_z2  [5];
	double  (* f0_z2 ) [4];
(f0_z2 = VPFX_f0_z2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_f1_z2  [5];
	double  (* f1_z2 ) [4];
(f1_z2 = VPFX_f1_z2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_if1_z2  [5];
	double  (* if1_z2 ) [4];
(if1_z2 = VPFX_if1_z2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_df0_z2  [5];
	double  (* df0_z2 ) [4];
(df0_z2 = VPFX_df0_z2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((df0_z2)[i])[inner_var_G0] = 0);
}
}}}
}	__m256d   VPFX_dif1_z2  [5];
	double  (* dif1_z2 ) [4];
(dif1_z2 = VPFX_dif1_z2);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
{
{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((dif1_z2)[i])[inner_var_G0] = 0);
}
}}}
}{
	__m256i   VPFX_ixx0  [1];
	int *  ixx0 = VPFX_ixx0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixx0)[inner_var_G0] = ((	(  (xx0)[inner_var_G0] >= Midx )
)?(1):(0)));
}
}	__m256i   VPFX_ixy0  [1];
	int *  ixy0 = VPFX_ixy0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixy0)[inner_var_G0] = ((	(  (xy0)[inner_var_G0] >= Midy )
)?(1):(0)));
}
}	__m256i   VPFX_ixz0  [1];
	int *  ixz0 = VPFX_ixz0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixz0)[inner_var_G0] = ((	(  (xz0)[inner_var_G0] >= Midz )
)?(1):(0)));
}
}	__m256i   VPFX_ixx1  [1];
	int *  ixx1 = VPFX_ixx1 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixx1)[inner_var_G0] = ((	(  (xx1)[inner_var_G0] >= Midx )
)?(1):(0)));
}
}	__m256i   VPFX_ixy1  [1];
	int *  ixy1 = VPFX_ixy1 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixy1)[inner_var_G0] = ((	(  (xy1)[inner_var_G0] >= Midy )
)?(1):(0)));
}
}	__m256i   VPFX_ixz1  [1];
	int *  ixz1 = VPFX_ixz1 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixz1)[inner_var_G0] = ((	(  (xz1)[inner_var_G0] >= Midz )
)?(1):(0)));
}
}}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[0])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[1])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[0])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[1])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[0])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[1])[inner_var_G0] = 1);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x1)[	(  0 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x1)[	(  0 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[	(  0 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 , 2 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x1)[	(  1 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x1)[	(  1 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rx1)[inner_var_G0] )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[	(  1 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	pow ( (rx1)[inner_var_G0] , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rx1)[inner_var_G0] )
 + 	pow ( (rx1)[inner_var_G0] , 2 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x1)[	(  2 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rx1)[inner_var_G0] )
 + 	pow ( (rx1)[inner_var_G0] , 2 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_x1)[	(  2 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * (rx1)[inner_var_G0] )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_x1)[	(  2 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rx1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_x1)[	(  3 + (ixx1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rx1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y1)[	(  0 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y1)[	(  0 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[	(  0 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 , 2 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y1)[	(  1 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y1)[	(  1 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (ry1)[inner_var_G0] )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[	(  1 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	pow ( (ry1)[inner_var_G0] , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (ry1)[inner_var_G0] )
 + 	pow ( (ry1)[inner_var_G0] , 2 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y1)[	(  2 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (ry1)[inner_var_G0] )
 + 	pow ( (ry1)[inner_var_G0] , 2 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_y1)[	(  2 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * (ry1)[inner_var_G0] )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_y1)[	(  2 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (ry1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_y1)[	(  3 + (ixy1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (ry1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z1)[	(  0 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z1)[	(  0 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[	(  0 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 , 2 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z1)[	(  1 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z1)[	(  1 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (rz1)[inner_var_G0] )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[	(  1 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  	(  2.50000000000000000e-01 * 	pow ( (rz1)[inner_var_G0] , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rz1)[inner_var_G0] )
 + 	pow ( (rz1)[inner_var_G0] , 2 )
 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z1)[	(  2 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (rz1)[inner_var_G0] )
 + 	pow ( (rz1)[inner_var_G0] , 2 )
 )
 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f1_z1)[	(  2 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  5.00000000000000000e-01 * (rz1)[inner_var_G0] )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((if1_z1)[	(  2 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rz1)[inner_var_G0] , 2 )
 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((f0_z1)[	(  3 + (ixz1)[inner_var_G0] )
])[inner_var_G0] = 	(  2.50000000000000000e-01 * 	pow ( (rz1)[inner_var_G0] , 2 )
 )
);
}
}{
	double  maxerr ;

(maxerr = 0.00000000000000000e+00);
	__m256d   VPFX_RPL00  [1];
	double *  RPL00 = VPFX_RPL00 ;

	__m256d   VPFX_RPL10  [1];
	double *  RPL10 = VPFX_RPL10 ;

	__m256d   VPFX_RPL20  [1];
	double *  RPL20 = VPFX_RPL20 ;

	__m256d   VPFX_RES  [3];
	double  (* RES ) [4];
(RES = VPFX_RES);
	__m256d   VPFX_L_RES  [3];
	double  (* L_RES ) [4];
(L_RES = VPFX_L_RES);
	__m256d   VPFX_JAC  [9];
	double  (* JAC ) [4];
(JAC = VPFX_JAC);
	__m256d   VPFX_IJAC  [9];
	double  (* IJAC ) [4];
(IJAC = VPFX_IJAC);
	__m256d   VPFX_simd_zero  [1];
	double *  simd_zero = VPFX_simd_zero ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((simd_zero)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  z ;


#pragma clang loop vectorize(disable)
	for ((z = 0) ; 	(  z < 32 )
 ; (z = 	(  z + 1 )
))
	{
{
{
	__m256d   VPFX_xx2  [1];
	double *  xx2 = VPFX_xx2 ;

((VPFX_xx2)[0] = (VPFX_X2)[0]);
	__m256d   VPFX_xy2  [1];
	double *  xy2 = VPFX_xy2 ;

((VPFX_xy2)[0] = (VPFX_Y2)[0]);
	__m256d   VPFX_xz2  [1];
	double *  xz2 = VPFX_xz2 ;

((VPFX_xz2)[0] = (VPFX_Z2)[0]);
	__m256d   VPFX_Midx2  [1];
	double *  Midx2 = VPFX_Midx2 ;

((VPFX_Midx2)[0] = 	_mm256_floor_pd ( (VPFX_xx2)[0] )
);
	__m256d   VPFX_Midy2  [1];
	double *  Midy2 = VPFX_Midy2 ;

((VPFX_Midy2)[0] = 	_mm256_floor_pd ( (VPFX_xy2)[0] )
);
	__m256d   VPFX_Midz2  [1];
	double *  Midz2 = VPFX_Midz2 ;

((VPFX_Midz2)[0] = 	_mm256_floor_pd ( (VPFX_xz2)[0] )
);
	__m256d   VPFX_rx2  [1];
	double *  rx2 = VPFX_rx2 ;

((VPFX_rx2)[0] = 	(  (VPFX_xx2)[0] - (VPFX_Midx2)[0] )
);
	__m256d   VPFX_ry2  [1];
	double *  ry2 = VPFX_ry2 ;

((VPFX_ry2)[0] = 	(  (VPFX_xy2)[0] - (VPFX_Midy2)[0] )
);
	__m256d   VPFX_rz2  [1];
	double *  rz2 = VPFX_rz2 ;

((VPFX_rz2)[0] = 	(  (VPFX_xz2)[0] - (VPFX_Midz2)[0] )
);
((VPFX_RPL00)[0] = 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
);
((VPFX_RPL10)[0] = 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
);
((VPFX_RPL20)[0] = 	(  	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * (VPFX_RPL10)[0] )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 * ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * (VPFX_RPL10)[0] )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
;
}) )
 * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * (VPFX_RPL10)[0] )
 + 	(  	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_f0_x2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_f1_x2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_if1_x2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_df0_x2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_dif1_x2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_f0_y2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_f1_y2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_if1_y2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_df0_y2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_dif1_y2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_f0_z2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_f1_z2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_if1_z2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_df0_z2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}{
	long  i ;

	for ((i = 0) ; 	(  i < 5 )
 ; (i = 	(  i + 1 )
))
	{
((VPFX_dif1_z2)[	(  	(  i * 1 )
 + 0 )
] = 	(  0 - ((__m256d ){}) )
);
}
}((VPFX_if1_x2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  1 - ((__m256d ){}) )
);
((VPFX_if1_x2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  1 - ((__m256d ){}) )
);
((VPFX_if1_y2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  1 - ((__m256d ){}) )
);
((VPFX_if1_y2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  1 - ((__m256d ){}) )
);
((VPFX_if1_z2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  1 - ((__m256d ){}) )
);
((VPFX_if1_z2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  1 - ((__m256d ){}) )
);
	__m256d   VPFX_ixx2  [1];
	double *  ixx2 = VPFX_ixx2 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixx2)[inner_var_G0] = 	(  (xx2)[inner_var_G0] >= Midx )
);
}
}	__m256d   VPFX_ixy2  [1];
	double *  ixy2 = VPFX_ixy2 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixy2)[inner_var_G0] = 	(  (xy2)[inner_var_G0] >= Midy )
);
}
}	__m256d   VPFX_ixz2  [1];
	double *  ixz2 = VPFX_ixz2 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((ixz2)[inner_var_G0] = 	(  (xz2)[inner_var_G0] >= Midz )
);
}
}	__m256d   VPFX_f0_0x2_nv_bac  [1];
	double *  f0_0x2_nv_bac = VPFX_f0_0x2_nv_bac ;

((VPFX_f0_0x2_nv_bac)[0] = 	(  2.50000000000000000e-01 * 	(  	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
 )
);
	__m256d   VPFX_df0_0x2_nv_bac  [1];
	double *  df0_0x2_nv_bac = VPFX_df0_0x2_nv_bac ;

((VPFX_df0_0x2_nv_bac)[0] = 	(  -5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
);
	__m256d   VPFX_dif1_0x2_nv_bac  [1];
	double *  dif1_0x2_nv_bac = VPFX_dif1_0x2_nv_bac ;

((VPFX_dif1_0x2_nv_bac)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
);
	__m256d   VPFX_f1_0x2_nv_bac  [1];
	double *  f1_0x2_nv_bac = VPFX_f1_0x2_nv_bac ;

((VPFX_f1_0x2_nv_bac)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
);
	__m256d   VPFX_if1_0x2_nv_bac  [1];
	double *  if1_0x2_nv_bac = VPFX_if1_0x2_nv_bac ;

((VPFX_if1_0x2_nv_bac)[0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	(  	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
 )
 )
);
	__m256d   VPFX_f0_1x2_nv_bac  [1];
	double *  f0_1x2_nv_bac = VPFX_f0_1x2_nv_bac ;

((VPFX_f0_1x2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
 )
 )
 )
);
	__m256d   VPFX_df0_1x2_nv_bac  [1];
	double *  df0_1x2_nv_bac = VPFX_df0_1x2_nv_bac ;

((VPFX_df0_1x2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
 )
 )
);
	__m256d   VPFX_dif1_1x2_nv_bac  [1];
	double *  dif1_1x2_nv_bac = VPFX_dif1_1x2_nv_bac ;

((VPFX_dif1_1x2_nv_bac)[0] = 	(  	(  5.00000000000000000e-01 * (VPFX_rx2)[0] )
 + 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
 )
);
	__m256d   VPFX_f1_1x2_nv_bac  [1];
	double *  f1_1x2_nv_bac = VPFX_f1_1x2_nv_bac ;

((VPFX_f1_1x2_nv_bac)[0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
 )
);
	__m256d   VPFX_if1_1x2_nv_bac  [1];
	double *  if1_1x2_nv_bac = VPFX_if1_1x2_nv_bac ;

((VPFX_if1_1x2_nv_bac)[0] = 	(  	(  2.50000000000000000e-01 * 	(  (VPFX_rx2)[0] * (VPFX_rx2)[0] )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (VPFX_rx2)[0] )
 + 	(  (VPFX_rx2)[0] * (VPFX_rx2)[0] )
 )
 )
 )
 )
);
	__m256d   VPFX_f0_2x2_nv_bac  [1];
	double *  f0_2x2_nv_bac = VPFX_f0_2x2_nv_bac ;

((VPFX_f0_2x2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (VPFX_rx2)[0] )
 + 	(  (VPFX_rx2)[0] * (VPFX_rx2)[0] )
 )
 )
 )
);
	__m256d   VPFX_df0_2x2_nv_bac  [1];
	double *  df0_2x2_nv_bac = VPFX_df0_2x2_nv_bac ;

((VPFX_df0_2x2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * (VPFX_rx2)[0] )
 )
 )
);
	__m256d   VPFX_dif1_2x2_nv_bac  [1];
	double *  dif1_2x2_nv_bac = VPFX_dif1_2x2_nv_bac ;

((VPFX_dif1_2x2_nv_bac)[0] = 	(  5.00000000000000000e-01 * (VPFX_rx2)[0] )
);
	__m256d   VPFX_f1_2x2_nv_bac  [1];
	double *  f1_2x2_nv_bac = VPFX_f1_2x2_nv_bac ;

((VPFX_f1_2x2_nv_bac)[0] = 	(  5.00000000000000000e-01 * (VPFX_rx2)[0] )
);
	__m256d   VPFX_if1_2x2_nv_bac  [1];
	double *  if1_2x2_nv_bac = VPFX_if1_2x2_nv_bac ;

((VPFX_if1_2x2_nv_bac)[0] = 	(  2.50000000000000000e-01 * 	(  (VPFX_rx2)[0] * (VPFX_rx2)[0] )
 )
);
	__m256d   VPFX_f0_3x2_nv_bac  [1];
	double *  f0_3x2_nv_bac = VPFX_f0_3x2_nv_bac ;

((VPFX_f0_3x2_nv_bac)[0] = 	(  2.50000000000000000e-01 * 	(  (VPFX_rx2)[0] * (VPFX_rx2)[0] )
 )
);
	__m256d   VPFX_df0_3x2_nv_bac  [1];
	double *  df0_3x2_nv_bac = VPFX_df0_3x2_nv_bac ;

((VPFX_df0_3x2_nv_bac)[0] = 	(  5.00000000000000000e-01 * (VPFX_rx2)[0] )
);
	__m256d   VPFX_f0_0y2_nv_bac  [1];
	double *  f0_0y2_nv_bac = VPFX_f0_0y2_nv_bac ;

((VPFX_f0_0y2_nv_bac)[0] = 	(  2.50000000000000000e-01 * 	(  	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
 )
);
	__m256d   VPFX_df0_0y2_nv_bac  [1];
	double *  df0_0y2_nv_bac = VPFX_df0_0y2_nv_bac ;

((VPFX_df0_0y2_nv_bac)[0] = 	(  -5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
);
	__m256d   VPFX_dif1_0y2_nv_bac  [1];
	double *  dif1_0y2_nv_bac = VPFX_dif1_0y2_nv_bac ;

((VPFX_dif1_0y2_nv_bac)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
);
	__m256d   VPFX_f1_0y2_nv_bac  [1];
	double *  f1_0y2_nv_bac = VPFX_f1_0y2_nv_bac ;

((VPFX_f1_0y2_nv_bac)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
);
	__m256d   VPFX_if1_0y2_nv_bac  [1];
	double *  if1_0y2_nv_bac = VPFX_if1_0y2_nv_bac ;

((VPFX_if1_0y2_nv_bac)[0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	(  	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
 )
 )
);
	__m256d   VPFX_f0_1y2_nv_bac  [1];
	double *  f0_1y2_nv_bac = VPFX_f0_1y2_nv_bac ;

((VPFX_f0_1y2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
 )
 )
 )
);
	__m256d   VPFX_df0_1y2_nv_bac  [1];
	double *  df0_1y2_nv_bac = VPFX_df0_1y2_nv_bac ;

((VPFX_df0_1y2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
 )
 )
);
	__m256d   VPFX_dif1_1y2_nv_bac  [1];
	double *  dif1_1y2_nv_bac = VPFX_dif1_1y2_nv_bac ;

((VPFX_dif1_1y2_nv_bac)[0] = 	(  	(  5.00000000000000000e-01 * (VPFX_ry2)[0] )
 + 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
 )
);
	__m256d   VPFX_f1_1y2_nv_bac  [1];
	double *  f1_1y2_nv_bac = VPFX_f1_1y2_nv_bac ;

((VPFX_f1_1y2_nv_bac)[0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
 )
);
	__m256d   VPFX_if1_1y2_nv_bac  [1];
	double *  if1_1y2_nv_bac = VPFX_if1_1y2_nv_bac ;

((VPFX_if1_1y2_nv_bac)[0] = 	(  	(  2.50000000000000000e-01 * 	(  (VPFX_ry2)[0] * (VPFX_ry2)[0] )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (VPFX_ry2)[0] )
 + 	(  (VPFX_ry2)[0] * (VPFX_ry2)[0] )
 )
 )
 )
 )
);
	__m256d   VPFX_f0_2y2_nv_bac  [1];
	double *  f0_2y2_nv_bac = VPFX_f0_2y2_nv_bac ;

((VPFX_f0_2y2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (VPFX_ry2)[0] )
 + 	(  (VPFX_ry2)[0] * (VPFX_ry2)[0] )
 )
 )
 )
);
	__m256d   VPFX_df0_2y2_nv_bac  [1];
	double *  df0_2y2_nv_bac = VPFX_df0_2y2_nv_bac ;

((VPFX_df0_2y2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * (VPFX_ry2)[0] )
 )
 )
);
	__m256d   VPFX_dif1_2y2_nv_bac  [1];
	double *  dif1_2y2_nv_bac = VPFX_dif1_2y2_nv_bac ;

((VPFX_dif1_2y2_nv_bac)[0] = 	(  5.00000000000000000e-01 * (VPFX_ry2)[0] )
);
	__m256d   VPFX_f1_2y2_nv_bac  [1];
	double *  f1_2y2_nv_bac = VPFX_f1_2y2_nv_bac ;

((VPFX_f1_2y2_nv_bac)[0] = 	(  5.00000000000000000e-01 * (VPFX_ry2)[0] )
);
	__m256d   VPFX_if1_2y2_nv_bac  [1];
	double *  if1_2y2_nv_bac = VPFX_if1_2y2_nv_bac ;

((VPFX_if1_2y2_nv_bac)[0] = 	(  2.50000000000000000e-01 * 	(  (VPFX_ry2)[0] * (VPFX_ry2)[0] )
 )
);
	__m256d   VPFX_f0_3y2_nv_bac  [1];
	double *  f0_3y2_nv_bac = VPFX_f0_3y2_nv_bac ;

((VPFX_f0_3y2_nv_bac)[0] = 	(  2.50000000000000000e-01 * 	(  (VPFX_ry2)[0] * (VPFX_ry2)[0] )
 )
);
	__m256d   VPFX_df0_3y2_nv_bac  [1];
	double *  df0_3y2_nv_bac = VPFX_df0_3y2_nv_bac ;

((VPFX_df0_3y2_nv_bac)[0] = 	(  5.00000000000000000e-01 * (VPFX_ry2)[0] )
);
	__m256d   VPFX_f0_0z2_nv_bac  [1];
	double *  f0_0z2_nv_bac = VPFX_f0_0z2_nv_bac ;

((VPFX_f0_0z2_nv_bac)[0] = 	(  2.50000000000000000e-01 * 	(  	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
 )
);
	__m256d   VPFX_df0_0z2_nv_bac  [1];
	double *  df0_0z2_nv_bac = VPFX_df0_0z2_nv_bac ;

((VPFX_df0_0z2_nv_bac)[0] = 	(  -5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
);
	__m256d   VPFX_dif1_0z2_nv_bac  [1];
	double *  dif1_0z2_nv_bac = VPFX_dif1_0z2_nv_bac ;

((VPFX_dif1_0z2_nv_bac)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
);
	__m256d   VPFX_f1_0z2_nv_bac  [1];
	double *  f1_0z2_nv_bac = VPFX_f1_0z2_nv_bac ;

((VPFX_f1_0z2_nv_bac)[0] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
);
	__m256d   VPFX_if1_0z2_nv_bac  [1];
	double *  if1_0z2_nv_bac = VPFX_if1_0z2_nv_bac ;

((VPFX_if1_0z2_nv_bac)[0] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	(  	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
 )
 )
);
	__m256d   VPFX_f0_1z2_nv_bac  [1];
	double *  f0_1z2_nv_bac = VPFX_f0_1z2_nv_bac ;

((VPFX_f0_1z2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
 )
 )
 )
);
	__m256d   VPFX_df0_1z2_nv_bac  [1];
	double *  df0_1z2_nv_bac = VPFX_df0_1z2_nv_bac ;

((VPFX_df0_1z2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
 )
 )
);
	__m256d   VPFX_dif1_1z2_nv_bac  [1];
	double *  dif1_1z2_nv_bac = VPFX_dif1_1z2_nv_bac ;

((VPFX_dif1_1z2_nv_bac)[0] = 	(  	(  5.00000000000000000e-01 * (VPFX_rz2)[0] )
 + 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
 )
);
	__m256d   VPFX_f1_1z2_nv_bac  [1];
	double *  f1_1z2_nv_bac = VPFX_f1_1z2_nv_bac ;

((VPFX_f1_1z2_nv_bac)[0] = 	(  	(  2.50000000000000000e-01 * 	(  2.00000000000000000e+00 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
 )
 )
 + 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
 )
);
	__m256d   VPFX_if1_1z2_nv_bac  [1];
	double *  if1_1z2_nv_bac = VPFX_if1_1z2_nv_bac ;

((VPFX_if1_1z2_nv_bac)[0] = 	(  	(  2.50000000000000000e-01 * 	(  (VPFX_rz2)[0] * (VPFX_rz2)[0] )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (VPFX_rz2)[0] )
 + 	(  (VPFX_rz2)[0] * (VPFX_rz2)[0] )
 )
 )
 )
 )
);
	__m256d   VPFX_f0_2z2_nv_bac  [1];
	double *  f0_2z2_nv_bac = VPFX_f0_2z2_nv_bac ;

((VPFX_f0_2z2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * (VPFX_rz2)[0] )
 + 	(  (VPFX_rz2)[0] * (VPFX_rz2)[0] )
 )
 )
 )
);
	__m256d   VPFX_df0_2z2_nv_bac  [1];
	double *  df0_2z2_nv_bac = VPFX_df0_2z2_nv_bac ;

((VPFX_df0_2z2_nv_bac)[0] = 	(  -2.50000000000000000e-01 * 	(  -2.00000000000000000e+00 + 	(  2.00000000000000000e+00 * (VPFX_rz2)[0] )
 )
 )
);
	__m256d   VPFX_dif1_2z2_nv_bac  [1];
	double *  dif1_2z2_nv_bac = VPFX_dif1_2z2_nv_bac ;

((VPFX_dif1_2z2_nv_bac)[0] = 	(  5.00000000000000000e-01 * (VPFX_rz2)[0] )
);
	__m256d   VPFX_f1_2z2_nv_bac  [1];
	double *  f1_2z2_nv_bac = VPFX_f1_2z2_nv_bac ;

((VPFX_f1_2z2_nv_bac)[0] = 	(  5.00000000000000000e-01 * (VPFX_rz2)[0] )
);
	__m256d   VPFX_if1_2z2_nv_bac  [1];
	double *  if1_2z2_nv_bac = VPFX_if1_2z2_nv_bac ;

((VPFX_if1_2z2_nv_bac)[0] = 	(  2.50000000000000000e-01 * 	(  (VPFX_rz2)[0] * (VPFX_rz2)[0] )
 )
);
	__m256d   VPFX_f0_3z2_nv_bac  [1];
	double *  f0_3z2_nv_bac = VPFX_f0_3z2_nv_bac ;

((VPFX_f0_3z2_nv_bac)[0] = 	(  2.50000000000000000e-01 * 	(  (VPFX_rz2)[0] * (VPFX_rz2)[0] )
 )
);
	__m256d   VPFX_df0_3z2_nv_bac  [1];
	double *  df0_3z2_nv_bac = VPFX_df0_3z2_nv_bac ;

((VPFX_df0_3z2_nv_bac)[0] = 	(  5.00000000000000000e-01 * (VPFX_rz2)[0] )
);
((VPFX_f0_x2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_f0_0x2_nv_bac)[0] )
 )
);
((VPFX_df0_x2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_df0_0x2_nv_bac)[0] )
 )
);
((VPFX_dif1_x2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_dif1_0x2_nv_bac)[0] )
 )
);
((VPFX_f1_x2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_f1_0x2_nv_bac)[0] )
 )
);
((VPFX_if1_x2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * 1.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_if1_0x2_nv_bac)[0] )
 )
);
((VPFX_f0_x2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_f0_0x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_f0_1x2_nv_bac)[0] )
 )
);
((VPFX_df0_x2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_df0_0x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_df0_1x2_nv_bac)[0] )
 )
);
((VPFX_dif1_x2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_dif1_0x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_dif1_1x2_nv_bac)[0] )
 )
);
((VPFX_f1_x2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_f1_0x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_f1_1x2_nv_bac)[0] )
 )
);
((VPFX_if1_x2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_if1_0x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_if1_1x2_nv_bac)[0] )
 )
);
((VPFX_f0_x2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_f0_1x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_f0_2x2_nv_bac)[0] )
 )
);
((VPFX_df0_x2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_df0_1x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_df0_2x2_nv_bac)[0] )
 )
);
((VPFX_dif1_x2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_dif1_1x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_dif1_2x2_nv_bac)[0] )
 )
);
((VPFX_f1_x2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_f1_1x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_f1_2x2_nv_bac)[0] )
 )
);
((VPFX_if1_x2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_if1_1x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_if1_2x2_nv_bac)[0] )
 )
);
((VPFX_f0_x2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_f0_2x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_f0_3x2_nv_bac)[0] )
 )
);
((VPFX_df0_x2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_df0_2x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * (VPFX_df0_3x2_nv_bac)[0] )
 )
);
((VPFX_dif1_x2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_dif1_2x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * 0 )
 )
);
((VPFX_f1_x2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_f1_2x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * 0 )
 )
);
((VPFX_if1_x2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_if1_2x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * 0 )
 )
);
((VPFX_f0_x2)[	(  	(  4 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_f0_3x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * 0 )
 )
);
((VPFX_df0_x2)[	(  	(  4 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixx2)[0] * (VPFX_df0_3x2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixx2)[0] )
 * 0 )
 )
);
((VPFX_f0_y2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_f0_0y2_nv_bac)[0] )
 )
);
((VPFX_df0_y2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_df0_0y2_nv_bac)[0] )
 )
);
((VPFX_dif1_y2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_dif1_0y2_nv_bac)[0] )
 )
);
((VPFX_f1_y2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_f1_0y2_nv_bac)[0] )
 )
);
((VPFX_if1_y2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * 1.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_if1_0y2_nv_bac)[0] )
 )
);
((VPFX_f0_y2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_f0_0y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_f0_1y2_nv_bac)[0] )
 )
);
((VPFX_df0_y2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_df0_0y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_df0_1y2_nv_bac)[0] )
 )
);
((VPFX_dif1_y2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_dif1_0y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_dif1_1y2_nv_bac)[0] )
 )
);
((VPFX_f1_y2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_f1_0y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_f1_1y2_nv_bac)[0] )
 )
);
((VPFX_if1_y2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_if1_0y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_if1_1y2_nv_bac)[0] )
 )
);
((VPFX_f0_y2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_f0_1y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_f0_2y2_nv_bac)[0] )
 )
);
((VPFX_df0_y2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_df0_1y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_df0_2y2_nv_bac)[0] )
 )
);
((VPFX_dif1_y2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_dif1_1y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_dif1_2y2_nv_bac)[0] )
 )
);
((VPFX_f1_y2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_f1_1y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_f1_2y2_nv_bac)[0] )
 )
);
((VPFX_if1_y2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_if1_1y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_if1_2y2_nv_bac)[0] )
 )
);
((VPFX_f0_y2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_f0_2y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_f0_3y2_nv_bac)[0] )
 )
);
((VPFX_df0_y2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_df0_2y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * (VPFX_df0_3y2_nv_bac)[0] )
 )
);
((VPFX_dif1_y2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_dif1_2y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * 0 )
 )
);
((VPFX_f1_y2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_f1_2y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * 0 )
 )
);
((VPFX_if1_y2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_if1_2y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * 0 )
 )
);
((VPFX_f0_y2)[	(  	(  4 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_f0_3y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * 0 )
 )
);
((VPFX_df0_y2)[	(  	(  4 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixy2)[0] * (VPFX_df0_3y2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixy2)[0] )
 * 0 )
 )
);
((VPFX_f0_z2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_f0_0z2_nv_bac)[0] )
 )
);
((VPFX_df0_z2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_df0_0z2_nv_bac)[0] )
 )
);
((VPFX_dif1_z2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_dif1_0z2_nv_bac)[0] )
 )
);
((VPFX_f1_z2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * 0.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_f1_0z2_nv_bac)[0] )
 )
);
((VPFX_if1_z2)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * 1.00000000000000000e+00 )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_if1_0z2_nv_bac)[0] )
 )
);
((VPFX_f0_z2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_f0_0z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_f0_1z2_nv_bac)[0] )
 )
);
((VPFX_df0_z2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_df0_0z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_df0_1z2_nv_bac)[0] )
 )
);
((VPFX_dif1_z2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_dif1_0z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_dif1_1z2_nv_bac)[0] )
 )
);
((VPFX_f1_z2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_f1_0z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_f1_1z2_nv_bac)[0] )
 )
);
((VPFX_if1_z2)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_if1_0z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_if1_1z2_nv_bac)[0] )
 )
);
((VPFX_f0_z2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_f0_1z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_f0_2z2_nv_bac)[0] )
 )
);
((VPFX_df0_z2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_df0_1z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_df0_2z2_nv_bac)[0] )
 )
);
((VPFX_dif1_z2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_dif1_1z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_dif1_2z2_nv_bac)[0] )
 )
);
((VPFX_f1_z2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_f1_1z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_f1_2z2_nv_bac)[0] )
 )
);
((VPFX_if1_z2)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_if1_1z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_if1_2z2_nv_bac)[0] )
 )
);
((VPFX_f0_z2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_f0_2z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_f0_3z2_nv_bac)[0] )
 )
);
((VPFX_df0_z2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_df0_2z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * (VPFX_df0_3z2_nv_bac)[0] )
 )
);
((VPFX_dif1_z2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_dif1_2z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * 0 )
 )
);
((VPFX_f1_z2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_f1_2z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * 0 )
 )
);
((VPFX_if1_z2)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_if1_2z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * 0 )
 )
);
((VPFX_f0_z2)[	(  	(  4 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_f0_3z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * 0 )
 )
);
((VPFX_df0_z2)[	(  	(  4 * 1 )
 + 0 )
] = 	(  	(  (VPFX_ixz2)[0] * (VPFX_df0_3z2_nv_bac)[0] )
 + 	(  	(  1.00000000000000000e+00 - (VPFX_ixz2)[0] )
 * 0 )
 )
);
}{
	__m256d   VPFX_B1z_intyX1Y1Z2Y2  [1];
	double *  B1z_intyX1Y1Z2Y2 = VPFX_B1z_intyX1Y1Z2Y2 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (VPFX_f0_z2)[	(  	(  xyzz * 1 )
 + 0 )
] * 	(  	(  (VPFX_if1_y2)[	(  	(  xyzy * 1 )
 + 0 )
] - (VPFX_if1_y1)[	(  	(  xyzy * 1 )
 + 0 )
] )
 * (VPFX_f1_x1)[	(  	(  xyzx * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B1z_intyX1Y1Z2Y2)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}	__m256d   VPFX_B1y_intzX1Y1Z1Z2  [1];
	double *  B1y_intzX1Y1Z1Z2 = VPFX_B1y_intzX1Y1Z1Z2 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (VPFX_f0_y1)[	(  	(  xyzy * 1 )
 + 0 )
] * 	(  	(  (VPFX_if1_z2)[	(  	(  xyzz * 1 )
 + 0 )
] - (VPFX_if1_z1)[	(  	(  xyzz * 1 )
 + 0 )
] )
 * (VPFX_f1_x1)[	(  	(  xyzx * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B1y_intzX1Y1Z1Z2)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}((VPFX_RES)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  	(  	(  Charge * 	(  ({
	(  1.00000000000000000e+00 / DELTAT )
;
}) * 	(  	(  -1.00000000000000000e+00 * (VPFX_B1y_intzX1Y1Z1Z2)[0] )
 + (VPFX_B1z_intyX1Y1Z2Y2)[0] )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  2.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_res_0)[0] )
 + (VPFX_simd_zero)[0] )
);
}{
	__m256d   VPFX_B1x_intzX1Y1Z1Z2  [1];
	double *  B1x_intzX1Y1Z1Z2 = VPFX_B1x_intzX1Y1Z1Z2 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (VPFX_f0_x1)[	(  	(  xyzx * 1 )
 + 0 )
] * 	(  	(  (VPFX_if1_z2)[	(  	(  xyzz * 1 )
 + 0 )
] - (VPFX_if1_z1)[	(  	(  xyzz * 1 )
 + 0 )
] )
 * (VPFX_f1_y1)[	(  	(  xyzy * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B1x_intzX1Y1Z1Z2)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}((VPFX_RES)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  	(  	(  Charge * 	(  ({
	(  1.00000000000000000e+00 / DELTAT )
;
}) * (VPFX_B1x_intzX1Y1Z1Z2)[0] )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_res_1)[0] )
 + (VPFX_simd_zero)[0] )
);
}((VPFX_RES)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  5.00000000000000000e-01 * 	(  (VPFX_X1)[0] + (VPFX_X2)[0] )
 )
 + XO )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_res_2)[0] )
 + (VPFX_simd_zero)[0] )
);
(maxerr = 0);
{
	int  i ;


#pragma clang loop vectorize(disable)
	for ((i = 0) ; 	(  i < 3 )
 ; (i = 	(  i + 1 )
))
	{
{
	__m256d   VPFX_absvalv  [1];
	double *  absvalv = VPFX_absvalv ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((absvalv)[inner_var_G0] = 	fabs ( ((RES)[i])[inner_var_G0] )
);
}
}	double  absval ;

(absval = 	fmax ( (absvalv)[0] , 	fmax ( (absvalv)[1] , 	fmax ( (absvalv)[2] , (absvalv)[3] )
 )
 )
);
(maxerr = ((	(  absval > maxerr )
)?(absval):(maxerr)));
}}
}	if (  	(  maxerr < Solve_Err )
  ){  
		break;

	}else{
		0;

	 }

((VPFX_JAC)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  	(  2.50000000000000000e-01 * 	(  Mass * 	(  	(  	(  -2.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  (VPFX_RPL00)[0] * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  (VPFX_RPL00)[0] * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  2.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) )
 )
 + 	(  -5.00000000000000000e-01 * 	(  ({
	(  1.00000000000000000e+00 / 	(  Tori_X0 * Tori_X0 )
 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_simd_zero)[0] )
);
((VPFX_JAC)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  	(  5.00000000000000000e-01 * 	(  Mass * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  	(  -2.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  (VPFX_RPL00)[0] * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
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
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  (VPFX_RPL00)[0] * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_simd_zero)[0] )
);
((VPFX_JAC)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  5.00000000000000000e-01 * 	(  Mass * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -2.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  (VPFX_RPL00)[0] * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_simd_zero)[0] )
);
{
	__m256d   VPFX_B1z_inty_yX1Y1Z2Y2  [1];
	double *  B1z_inty_yX1Y1Z2Y2 = VPFX_B1z_inty_yX1Y1Z2Y2 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (VPFX_f0_z2)[	(  	(  xyzz * 1 )
 + 0 )
] * 	(  (VPFX_dif1_y2)[	(  	(  xyzy * 1 )
 + 0 )
] * (VPFX_f1_x1)[	(  	(  xyzx * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B1z_inty_yX1Y1Z2Y2)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}((VPFX_JAC)[	(  	(  3 * 1 )
 + 0 )
] = 	(  	(  	(  Charge * 	(  ({
	(  1.00000000000000000e+00 / DELTAT )
;
}) * (VPFX_B1z_inty_yX1Y1Z2Y2)[0] )
 )
 + 	(  	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  (VPFX_RPL00)[0] * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + 	(  1.00000000000000000e+00 * 	(  Mass * 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  (VPFX_RPL00)[0] * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_simd_zero)[0] )
);
}((VPFX_JAC)[	(  	(  4 * 1 )
 + 0 )
] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  DELTA_Y * 	(  DELTA_Y * 	(  DELTA_Y * DELTA_Y )
 )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * 	(  DELTAT * 	(  DELTAT * DELTAT )
 )
 )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * 	(  (VPFX_RPL00)[0] * 	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 )
 )
 * 	(  	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_simd_zero)[0] )
);
((VPFX_JAC)[	(  	(  5 * 1 )
 + 0 )
] = 	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * 	(  DELTAT * 	(  DELTAT * DELTAT )
 )
 )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_simd_zero)[0] )
);
{
	__m256d   VPFX_B1z_inty_zX1Y1Z2Y2  [1];
	double *  B1z_inty_zX1Y1Z2Y2 = VPFX_B1z_inty_zX1Y1Z2Y2 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB1)[	(  	(  allidx * 3 )
 + 2 )
] * 	(  (VPFX_df0_z2)[	(  	(  xyzz * 1 )
 + 0 )
] * 	(  	(  (VPFX_if1_y2)[	(  	(  xyzy * 1 )
 + 0 )
] - (VPFX_if1_y1)[	(  	(  xyzy * 1 )
 + 0 )
] )
 * (VPFX_f1_x1)[	(  	(  xyzx * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B1z_inty_zX1Y1Z2Y2)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}	__m256d   VPFX_B1y_intz_zX1Y1Z1Z2  [1];
	double *  B1y_intz_zX1Y1Z1Z2 = VPFX_B1y_intz_zX1Y1Z1Z2 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB1)[	(  	(  allidx * 3 )
 + 1 )
] * 	(  (VPFX_f0_y1)[	(  	(  xyzy * 1 )
 + 0 )
] * 	(  (VPFX_dif1_z2)[	(  	(  xyzz * 1 )
 + 0 )
] * (VPFX_f1_x1)[	(  	(  xyzx * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B1y_intz_zX1Y1Z1Z2)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}((VPFX_JAC)[	(  	(  6 * 1 )
 + 0 )
] = 	(  	(  	(  Charge * 	(  ({
	(  1.00000000000000000e+00 / DELTAT )
;
}) * 	(  	(  -1.00000000000000000e+00 * (VPFX_B1y_intz_zX1Y1Z1Z2)[0] )
 + (VPFX_B1z_inty_zX1Y1Z2Y2)[0] )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  2.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  ({
	(  1.00000000000000000e+00 / Tori_X0 )
;
}) * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  (VPFX_RPL00)[0] * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_simd_zero)[0] )
);
}{
	__m256d   VPFX_B1x_intz_zX1Y1Z1Z2  [1];
	double *  B1x_intz_zX1Y1Z1Z2 = VPFX_B1x_intz_zX1Y1Z1Z2 ;

{
	__m256d   VPFX_sum0  [1];
	double *  sum0 = VPFX_sum0 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((sum0)[inner_var_G0] = 0.00000000000000000e+00);
}
}{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
((VPFX_sum0)[0] = 	(  (VPFX_sum0)[0] + 	(  (shB1)[	(  	(  allidx * 3 )
 + 0 )
] * 	(  (VPFX_f0_x1)[	(  	(  xyzx * 1 )
 + 0 )
] * 	(  (VPFX_dif1_z2)[	(  	(  xyzz * 1 )
 + 0 )
] * (VPFX_f1_y1)[	(  	(  xyzy * 1 )
 + 0 )
] )
 )
 )
 )
);
}}
}}}
}}}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((B1x_intz_zX1Y1Z1Z2)[inner_var_G0] = (sum0)[inner_var_G0]);
}
}}((VPFX_JAC)[	(  	(  7 * 1 )
 + 0 )
] = 	(  	(  	(  Charge * 	(  ({
	(  1.00000000000000000e+00 / DELTAT )
;
}) * (VPFX_B1x_intz_zX1Y1Z1Z2)[0] )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * 	(  DELTAT * 	(  DELTAT * DELTAT )
 )
 )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_simd_zero)[0] )
);
}((VPFX_JAC)[	(  	(  8 * 1 )
 + 0 )
] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  DELTA_Z * 	(  DELTA_Z * 	(  DELTA_Z * DELTA_Z )
 )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * 	(  DELTAT * 	(  DELTAT * DELTAT )
 )
 )
 )
;
}) * 	(  	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 * 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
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
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  ({
	(  1.00000000000000000e+00 / 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
;
}) * 	_mm256_sqrt_pd ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_X * DELTA_X )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_X1)[0] )
 + (VPFX_X2)[0] )
 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Y * DELTA_Y )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  (VPFX_RPL00)[0] * (VPFX_RPL00)[0] )
 * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Y1)[0] )
 + (VPFX_Y2)[0] )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	(  DELTA_Z * DELTA_Z )
 * 	(  ({
	(  1.00000000000000000e+00 / 	(  DELTAT * DELTAT )
 )
;
}) * 	(  	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 * 	(  	(  -1.00000000000000000e+00 * (VPFX_Z1)[0] )
 + (VPFX_Z2)[0] )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + (VPFX_simd_zero)[0] )
);
{
	__m256d   VPFX_r00  [1];
	double *  r00 = VPFX_r00 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((r00)[inner_var_G0] = ((JAC)[0])[inner_var_G0]);
}
}	__m256d   VPFX_r10  [1];
	double *  r10 = VPFX_r10 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((r10)[inner_var_G0] = ((JAC)[3])[inner_var_G0]);
}
}	__m256d   VPFX_r20  [1];
	double *  r20 = VPFX_r20 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((r20)[inner_var_G0] = ((JAC)[6])[inner_var_G0]);
}
}	__m256d   VPFX_r01  [1];
	double *  r01 = VPFX_r01 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((r01)[inner_var_G0] = ((JAC)[1])[inner_var_G0]);
}
}	__m256d   VPFX_r11  [1];
	double *  r11 = VPFX_r11 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((r11)[inner_var_G0] = ((JAC)[4])[inner_var_G0]);
}
}	__m256d   VPFX_r21  [1];
	double *  r21 = VPFX_r21 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((r21)[inner_var_G0] = ((JAC)[7])[inner_var_G0]);
}
}	__m256d   VPFX_r02  [1];
	double *  r02 = VPFX_r02 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((r02)[inner_var_G0] = ((JAC)[2])[inner_var_G0]);
}
}	__m256d   VPFX_r12  [1];
	double *  r12 = VPFX_r12 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((r12)[inner_var_G0] = ((JAC)[5])[inner_var_G0]);
}
}	__m256d   VPFX_r22  [1];
	double *  r22 = VPFX_r22 ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((r22)[inner_var_G0] = ((JAC)[8])[inner_var_G0]);
}
}	__m256d   VPFX_jactmp  [1];
	double *  jactmp = VPFX_jactmp ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((jactmp)[inner_var_G0] = 	(  1 / 	(  	(  (r02)[inner_var_G0] * 	(  	(  -1.00000000000000000e+00 * 	(  (r11)[inner_var_G0] * (r20)[inner_var_G0] )
 )
 + 	(  (r10)[inner_var_G0] * (r21)[inner_var_G0] )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  (r01)[inner_var_G0] * 	(  	(  -1.00000000000000000e+00 * 	(  (r12)[inner_var_G0] * (r20)[inner_var_G0] )
 )
 + 	(  (r10)[inner_var_G0] * (r22)[inner_var_G0] )
 )
 )
 )
 + 	(  (r00)[inner_var_G0] * 	(  	(  -1.00000000000000000e+00 * 	(  (r12)[inner_var_G0] * (r21)[inner_var_G0] )
 )
 + 	(  (r11)[inner_var_G0] * (r22)[inner_var_G0] )
 )
 )
 )
 )
 )
);
}
}((VPFX_IJAC)[	(  	(  0 * 1 )
 + 0 )
] = 	(  (VPFX_jactmp)[0] * 	(  	(  -1.00000000000000000e+00 * 	(  (VPFX_r12)[0] * (VPFX_r21)[0] )
 )
 + 	(  (VPFX_r11)[0] * (VPFX_r22)[0] )
 )
 )
);
((VPFX_IJAC)[	(  	(  3 * 1 )
 + 0 )
] = 	(  (VPFX_jactmp)[0] * 	(  	(  (VPFX_r12)[0] * (VPFX_r20)[0] )
 + 	(  -1.00000000000000000e+00 * 	(  (VPFX_r10)[0] * (VPFX_r22)[0] )
 )
 )
 )
);
((VPFX_IJAC)[	(  	(  6 * 1 )
 + 0 )
] = 	(  (VPFX_jactmp)[0] * 	(  	(  -1.00000000000000000e+00 * 	(  (VPFX_r11)[0] * (VPFX_r20)[0] )
 )
 + 	(  (VPFX_r10)[0] * (VPFX_r21)[0] )
 )
 )
);
((VPFX_IJAC)[	(  	(  1 * 1 )
 + 0 )
] = 	(  (VPFX_jactmp)[0] * 	(  	(  (VPFX_r02)[0] * (VPFX_r21)[0] )
 + 	(  -1.00000000000000000e+00 * 	(  (VPFX_r01)[0] * (VPFX_r22)[0] )
 )
 )
 )
);
((VPFX_IJAC)[	(  	(  4 * 1 )
 + 0 )
] = 	(  (VPFX_jactmp)[0] * 	(  	(  -1.00000000000000000e+00 * 	(  (VPFX_r02)[0] * (VPFX_r20)[0] )
 )
 + 	(  (VPFX_r00)[0] * (VPFX_r22)[0] )
 )
 )
);
((VPFX_IJAC)[	(  	(  7 * 1 )
 + 0 )
] = 	(  (VPFX_jactmp)[0] * 	(  	(  (VPFX_r01)[0] * (VPFX_r20)[0] )
 + 	(  -1.00000000000000000e+00 * 	(  (VPFX_r00)[0] * (VPFX_r21)[0] )
 )
 )
 )
);
((VPFX_IJAC)[	(  	(  2 * 1 )
 + 0 )
] = 	(  (VPFX_jactmp)[0] * 	(  	(  -1.00000000000000000e+00 * 	(  (VPFX_r02)[0] * (VPFX_r11)[0] )
 )
 + 	(  (VPFX_r01)[0] * (VPFX_r12)[0] )
 )
 )
);
((VPFX_IJAC)[	(  	(  5 * 1 )
 + 0 )
] = 	(  (VPFX_jactmp)[0] * 	(  	(  (VPFX_r02)[0] * (VPFX_r10)[0] )
 + 	(  -1.00000000000000000e+00 * 	(  (VPFX_r00)[0] * (VPFX_r12)[0] )
 )
 )
 )
);
((VPFX_IJAC)[	(  	(  8 * 1 )
 + 0 )
] = 	(  (VPFX_jactmp)[0] * 	(  	(  -1.00000000000000000e+00 * 	(  (VPFX_r01)[0] * (VPFX_r10)[0] )
 )
 + 	(  (VPFX_r00)[0] * (VPFX_r11)[0] )
 )
 )
);
}((VPFX_L_RES)[	(  	(  0 * 1 )
 + 0 )
] = 	(  	(  (VPFX_IJAC)[	(  	(  0 * 1 )
 + 0 )
] * (VPFX_RES)[	(  	(  0 * 1 )
 + 0 )
] )
 + 	(  	(  (VPFX_IJAC)[	(  	(  1 * 1 )
 + 0 )
] * (VPFX_RES)[	(  	(  1 * 1 )
 + 0 )
] )
 + 	(  (VPFX_IJAC)[	(  	(  2 * 1 )
 + 0 )
] * (VPFX_RES)[	(  	(  2 * 1 )
 + 0 )
] )
 )
 )
);
((VPFX_L_RES)[	(  	(  1 * 1 )
 + 0 )
] = 	(  	(  (VPFX_IJAC)[	(  	(  3 * 1 )
 + 0 )
] * (VPFX_RES)[	(  	(  0 * 1 )
 + 0 )
] )
 + 	(  	(  (VPFX_IJAC)[	(  	(  4 * 1 )
 + 0 )
] * (VPFX_RES)[	(  	(  1 * 1 )
 + 0 )
] )
 + 	(  (VPFX_IJAC)[	(  	(  5 * 1 )
 + 0 )
] * (VPFX_RES)[	(  	(  2 * 1 )
 + 0 )
] )
 )
 )
);
((VPFX_L_RES)[	(  	(  2 * 1 )
 + 0 )
] = 	(  	(  (VPFX_IJAC)[	(  	(  6 * 1 )
 + 0 )
] * (VPFX_RES)[	(  	(  0 * 1 )
 + 0 )
] )
 + 	(  	(  (VPFX_IJAC)[	(  	(  7 * 1 )
 + 0 )
] * (VPFX_RES)[	(  	(  1 * 1 )
 + 0 )
] )
 + 	(  (VPFX_IJAC)[	(  	(  8 * 1 )
 + 0 )
] * (VPFX_RES)[	(  	(  2 * 1 )
 + 0 )
] )
 )
 )
);
((VPFX_X2)[0] = 	(  (VPFX_X2)[0] - (VPFX_L_RES)[	(  	(  0 * 1 )
 + 0 )
] )
);
((VPFX_Y2)[0] = 	(  (VPFX_Y2)[0] - (VPFX_L_RES)[	(  	(  1 * 1 )
 + 0 )
] )
);
((VPFX_Z2)[0] = 	(  (VPFX_Z2)[0] - (VPFX_L_RES)[	(  	(  2 * 1 )
 + 0 )
] )
);
}}
}}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((local_particle_head)[	(  g + inner_var_G0 )
])[0] = 	(  (X2)[inner_var_G0] + 5.00000000000000000e-01 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((local_particle_head)[	(  g + inner_var_G0 )
])[1] = 	(  (Y2)[inner_var_G0] + 5.00000000000000000e-01 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((local_particle_head)[	(  g + inner_var_G0 )
])[2] = 	(  (Z2)[inner_var_G0] + 5.00000000000000000e-01 )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((local_particle_head)[	(  g + inner_var_G0 )
])[3] = 	(  	(  (X2)[inner_var_G0] - (xx1)[inner_var_G0] )
 / Deltat )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((local_particle_head)[	(  g + inner_var_G0 )
])[4] = 	(  	(  (Y2)[inner_var_G0] - (xy1)[inner_var_G0] )
 / Deltat )
);
}
}{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
(((local_particle_head)[	(  g + inner_var_G0 )
])[5] = 	(  	(  (Z2)[inner_var_G0] - (xz1)[inner_var_G0] )
 / Deltat )
);
}
}{
{
	int  xyzz ;


#pragma clang loop vectorize(disable)
	for ((xyzz = 0) ; 	(  xyzz < 5 )
 ; (xyzz = 	(  xyzz + 1 )
))
	{
{
{
	int  xyzy ;


#pragma clang loop vectorize(disable)
	for ((xyzy = 0) ; 	(  xyzy < 5 )
 ; (xyzy = 	(  xyzy + 1 )
))
	{
{
{
	int  xyzx ;


#pragma clang loop vectorize(disable)
	for ((xyzx = 0) ; 	(  xyzx < 5 )
 ; (xyzx = 	(  xyzx + 1 )
))
	{
{
	int  allidx ;

(allidx = 	(  xyzx + 	(  5 * 	(  xyzy + 	(  5 * xyzz )
 )
 )
 )
);
	__m256d   VPFX_Jx  [1];
	double *  Jx = VPFX_Jx ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((Jx)[inner_var_G0] = 	(  grid_geo_x * 	(  	(  ((if1_x2)[xyzx])[inner_var_G0] - ((if1_x1)[xyzx])[inner_var_G0] )
 * 	(  ((f0_y2)[xyzy])[inner_var_G0] * ((f0_z2)[xyzz])[inner_var_G0] )
 )
 )
);
}
}((shJ0)[	(  	(  3 * allidx )
 + 0 )
] = 	(  (shJ0)[	(  	(  3 * allidx )
 + 0 )
] + 	(  	(  Tori_X0 / 	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 )
 * 	(  Charge0 * 	(  (Jx)[0] + 	(  (Jx)[1] + 	(  (Jx)[2] + (Jx)[3] )
 )
 )
 )
 )
 )
);
	__m256d   VPFX_Jy  [1];
	double *  Jy = VPFX_Jy ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((Jy)[inner_var_G0] = 	(  grid_geo_y * 	(  	(  ((if1_y2)[xyzy])[inner_var_G0] - ((if1_y1)[xyzy])[inner_var_G0] )
 * 	(  ((f0_x1)[xyzx])[inner_var_G0] * ((f0_z2)[xyzz])[inner_var_G0] )
 )
 )
);
}
}((shJ0)[	(  	(  3 * allidx )
 + 1 )
] = 	(  (shJ0)[	(  	(  3 * allidx )
 + 1 )
] + 	(  	(  	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 / Tori_X0 )
 * 	(  Charge0 * 	(  (Jy)[0] + 	(  (Jy)[1] + 	(  (Jy)[2] + (Jy)[3] )
 )
 )
 )
 )
 )
);
	__m256d   VPFX_Jz  [1];
	double *  Jz = VPFX_Jz ;

{
	int  inner_var_G0 ;

	for ((inner_var_G0 = 0) ; 	(  inner_var_G0 < 4 )
 ; (inner_var_G0 = 	(  inner_var_G0 + 1 )
))
	{
((Jz)[inner_var_G0] = 	(  grid_geo_z * 	(  	(  ((if1_z2)[xyzz])[inner_var_G0] - ((if1_z1)[xyzz])[inner_var_G0] )
 * 	(  ((f0_x1)[xyzx])[inner_var_G0] * ((f0_y1)[xyzy])[inner_var_G0] )
 )
 )
);
}
}((shJ0)[	(  	(  3 * allidx )
 + 2 )
] = 	(  (shJ0)[	(  	(  3 * allidx )
 + 2 )
] + 	(  	(  Tori_X0 / 	(  Tori_X0 + 	(  XO + 	(  Bidx + xyzx )
 )
 )
 )
 * 	(  Charge0 * 	(  (Jz)[0] + 	(  (Jz)[1] + 	(  (Jz)[2] + (Jz)[3] )
 )
 )
 )
 )
 )
);
}}
}}}
}}}
}}}{
}}
	for (0 ; 	(  g < load0 )
 ; (g = 	(  g + 1 )
))
	{
	double   a_f  [	(  1 * 3 )
];
{
	double  vx0 = ((local_particle_head)[g])[3] ;

	double  vy0 = ((local_particle_head)[g])[4] ;

	double  vz0 = ((local_particle_head)[g])[5] ;

	double  xx1 = 	(  ((local_particle_head)[g])[0] - 5.00000000000000000e-01 )
 ;

	double  xy1 = 	(  ((local_particle_head)[g])[1] - 5.00000000000000000e-01 )
 ;

	double  xz1 = 	(  ((local_particle_head)[g])[2] - 5.00000000000000000e-01 )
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
] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 , 2 )
 )
);
((f1_x0)[	(  0 + ixx0 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 )
);
((if1_x0)[	(  0 + ixx0 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 , 2 )
 )
 )
);
((f0_x0)[	(  1 + ixx0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx0 )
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
] = 	(  	(  2.50000000000000000e-01 * 	pow ( rx0 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + 	pow ( rx0 , 2 )
 )
 )
 )
 )
);
((f0_x0)[	(  2 + ixx0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx0 )
 + 	pow ( rx0 , 2 )
 )
 )
 )
);
((f1_x0)[	(  2 + ixx0 )
] = 	(  5.00000000000000000e-01 * rx0 )
);
((if1_x0)[	(  2 + ixx0 )
] = 	(  2.50000000000000000e-01 * 	pow ( rx0 , 2 )
 )
);
((f0_x0)[	(  3 + ixx0 )
] = 	(  2.50000000000000000e-01 * 	pow ( rx0 , 2 )
 )
);
((f0_y0)[	(  0 + ixy0 )
] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 , 2 )
 )
);
((f1_y0)[	(  0 + ixy0 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 )
);
((if1_y0)[	(  0 + ixy0 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 , 2 )
 )
 )
);
((f0_y0)[	(  1 + ixy0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry0 )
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
] = 	(  	(  2.50000000000000000e-01 * 	pow ( ry0 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + 	pow ( ry0 , 2 )
 )
 )
 )
 )
);
((f0_y0)[	(  2 + ixy0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry0 )
 + 	pow ( ry0 , 2 )
 )
 )
 )
);
((f1_y0)[	(  2 + ixy0 )
] = 	(  5.00000000000000000e-01 * ry0 )
);
((if1_y0)[	(  2 + ixy0 )
] = 	(  2.50000000000000000e-01 * 	pow ( ry0 , 2 )
 )
);
((f0_y0)[	(  3 + ixy0 )
] = 	(  2.50000000000000000e-01 * 	pow ( ry0 , 2 )
 )
);
((f0_z0)[	(  0 + ixz0 )
] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 , 2 )
 )
);
((f1_z0)[	(  0 + ixz0 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 )
);
((if1_z0)[	(  0 + ixz0 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 , 2 )
 )
 )
);
((f0_z0)[	(  1 + ixz0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz0 )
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
] = 	(  	(  2.50000000000000000e-01 * 	pow ( rz0 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + 	pow ( rz0 , 2 )
 )
 )
 )
 )
);
((f0_z0)[	(  2 + ixz0 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz0 )
 + 	pow ( rz0 , 2 )
 )
 )
 )
);
((f1_z0)[	(  2 + ixz0 )
] = 	(  5.00000000000000000e-01 * rz0 )
);
((if1_z0)[	(  2 + ixz0 )
] = 	(  2.50000000000000000e-01 * 	pow ( rz0 , 2 )
 )
);
((f0_z0)[	(  3 + ixz0 )
] = 	(  2.50000000000000000e-01 * 	pow ( rz0 , 2 )
 )
);
((f0_x1)[	(  0 + ixx1 )
] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 , 2 )
 )
);
((f1_x1)[	(  0 + ixx1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((if1_x1)[	(  0 + ixx1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 , 2 )
 )
 )
);
((f0_x1)[	(  1 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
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
] = 	(  	(  2.50000000000000000e-01 * 	pow ( rx1 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + 	pow ( rx1 , 2 )
 )
 )
 )
 )
);
((f0_x1)[	(  2 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + 	pow ( rx1 , 2 )
 )
 )
 )
);
((f1_x1)[	(  2 + ixx1 )
] = 	(  5.00000000000000000e-01 * rx1 )
);
((if1_x1)[	(  2 + ixx1 )
] = 	(  2.50000000000000000e-01 * 	pow ( rx1 , 2 )
 )
);
((f0_x1)[	(  3 + ixx1 )
] = 	(  2.50000000000000000e-01 * 	pow ( rx1 , 2 )
 )
);
((f0_y1)[	(  0 + ixy1 )
] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 , 2 )
 )
);
((f1_y1)[	(  0 + ixy1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((if1_y1)[	(  0 + ixy1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 , 2 )
 )
 )
);
((f0_y1)[	(  1 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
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
] = 	(  	(  2.50000000000000000e-01 * 	pow ( ry1 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + 	pow ( ry1 , 2 )
 )
 )
 )
 )
);
((f0_y1)[	(  2 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + 	pow ( ry1 , 2 )
 )
 )
 )
);
((f1_y1)[	(  2 + ixy1 )
] = 	(  5.00000000000000000e-01 * ry1 )
);
((if1_y1)[	(  2 + ixy1 )
] = 	(  2.50000000000000000e-01 * 	pow ( ry1 , 2 )
 )
);
((f0_y1)[	(  3 + ixy1 )
] = 	(  2.50000000000000000e-01 * 	pow ( ry1 , 2 )
 )
);
((f0_z1)[	(  0 + ixz1 )
] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 , 2 )
 )
);
((f1_z1)[	(  0 + ixz1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((if1_z1)[	(  0 + ixz1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 , 2 )
 )
 )
);
((f0_z1)[	(  1 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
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
] = 	(  	(  2.50000000000000000e-01 * 	pow ( rz1 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + 	pow ( rz1 , 2 )
 )
 )
 )
 )
);
((f0_z1)[	(  2 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + 	pow ( rz1 , 2 )
 )
 )
 )
);
((f1_z1)[	(  2 + ixz1 )
] = 	(  5.00000000000000000e-01 * rz1 )
);
((if1_z1)[	(  2 + ixz1 )
] = 	(  2.50000000000000000e-01 * 	pow ( rz1 , 2 )
 )
);
((f0_z1)[	(  3 + ixz1 )
] = 	(  2.50000000000000000e-01 * 	pow ( rz1 , 2 )
 )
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
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  -2.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 , 2 )
 )
 )
 )
 )
 )
 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 , 2 )
 )
 )
 )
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
 + 	(  	(  -1.00000000000000000e+00 * 	(  Charge * 	(  	pow ( DELTAT , -1 )
 * B0z_intxX0Y1Z1X1 )
 )
 )
 + 	(  Mass * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 , 2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 , 2 )
 )
 )
 )
 )
 )
 )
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
 + 	(  	(  Charge * 	(  	pow ( DELTAT , -1 )
 * 	(  	(  -1.00000000000000000e+00 * B0x_intyX0Y0Z1Y1 )
 + B0y_intxX0Y1Z1X1 )
 )
 )
 + 	(  Mass * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X0 )
 + X1 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X0 + X1 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y0 )
 + Y1 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z0 )
 + Z1 )
 , 2 )
 )
 )
 )
 )
 )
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
] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 , 2 )
 )
);
((f1_x1)[	(  0 + ixx1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 )
);
((if1_x1)[	(  0 + ixx1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 , 2 )
 )
 )
);
((f0_x1)[	(  1 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx1 )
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
] = 	(  	(  2.50000000000000000e-01 * 	pow ( rx1 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + 	pow ( rx1 , 2 )
 )
 )
 )
 )
);
((f0_x1)[	(  2 + ixx1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx1 )
 + 	pow ( rx1 , 2 )
 )
 )
 )
);
((f1_x1)[	(  2 + ixx1 )
] = 	(  5.00000000000000000e-01 * rx1 )
);
((if1_x1)[	(  2 + ixx1 )
] = 	(  2.50000000000000000e-01 * 	pow ( rx1 , 2 )
 )
);
((f0_x1)[	(  3 + ixx1 )
] = 	(  2.50000000000000000e-01 * 	pow ( rx1 , 2 )
 )
);
((f0_y1)[	(  0 + ixy1 )
] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 , 2 )
 )
);
((f1_y1)[	(  0 + ixy1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 )
);
((if1_y1)[	(  0 + ixy1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 , 2 )
 )
 )
);
((f0_y1)[	(  1 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry1 )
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
] = 	(  	(  2.50000000000000000e-01 * 	pow ( ry1 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + 	pow ( ry1 , 2 )
 )
 )
 )
 )
);
((f0_y1)[	(  2 + ixy1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry1 )
 + 	pow ( ry1 , 2 )
 )
 )
 )
);
((f1_y1)[	(  2 + ixy1 )
] = 	(  5.00000000000000000e-01 * ry1 )
);
((if1_y1)[	(  2 + ixy1 )
] = 	(  2.50000000000000000e-01 * 	pow ( ry1 , 2 )
 )
);
((f0_y1)[	(  3 + ixy1 )
] = 	(  2.50000000000000000e-01 * 	pow ( ry1 , 2 )
 )
);
((f0_z1)[	(  0 + ixz1 )
] = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 , 2 )
 )
);
((f1_z1)[	(  0 + ixz1 )
] = 	(  5.00000000000000000e-01 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 )
);
((if1_z1)[	(  0 + ixz1 )
] = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 , 2 )
 )
 )
);
((f0_z1)[	(  1 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz1 )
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
] = 	(  	(  2.50000000000000000e-01 * 	pow ( rz1 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + 	pow ( rz1 , 2 )
 )
 )
 )
 )
);
((f0_z1)[	(  2 + ixz1 )
] = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz1 )
 + 	pow ( rz1 , 2 )
 )
 )
 )
);
((f1_z1)[	(  2 + ixz1 )
] = 	(  5.00000000000000000e-01 * rz1 )
);
((if1_z1)[	(  2 + ixz1 )
] = 	(  2.50000000000000000e-01 * 	pow ( rz1 , 2 )
 )
);
((f0_z1)[	(  3 + ixz1 )
] = 	(  2.50000000000000000e-01 * 	pow ( rz1 , 2 )
 )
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

(RPL00 = 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
);
(RPL10 = 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
);
(RPL20 = 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * RPL10 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 , 0.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * RPL10 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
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

(f0_0x2_nv_bac = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 , 2 )
 )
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

(if1_0x2_nv_bac = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 , 2 )
 )
 )
);
	double  f0_1x2_nv_bac ;

(f0_1x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rx2 )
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

(if1_1x2_nv_bac = 	(  	(  2.50000000000000000e-01 * 	pow ( rx2 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + 	pow ( rx2 , 2 )
 )
 )
 )
 )
);
	double  f0_2x2_nv_bac ;

(f0_2x2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rx2 )
 + 	pow ( rx2 , 2 )
 )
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

(if1_2x2_nv_bac = 	(  2.50000000000000000e-01 * 	pow ( rx2 , 2 )
 )
);
	double  f0_3x2_nv_bac ;

(f0_3x2_nv_bac = 	(  2.50000000000000000e-01 * 	pow ( rx2 , 2 )
 )
);
	double  df0_3x2_nv_bac ;

(df0_3x2_nv_bac = 	(  5.00000000000000000e-01 * rx2 )
);
	double  f0_0y2_nv_bac ;

(f0_0y2_nv_bac = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 , 2 )
 )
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

(if1_0y2_nv_bac = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 , 2 )
 )
 )
);
	double  f0_1y2_nv_bac ;

(f0_1y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * ry2 )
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

(if1_1y2_nv_bac = 	(  	(  2.50000000000000000e-01 * 	pow ( ry2 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + 	pow ( ry2 , 2 )
 )
 )
 )
 )
);
	double  f0_2y2_nv_bac ;

(f0_2y2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * ry2 )
 + 	pow ( ry2 , 2 )
 )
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

(if1_2y2_nv_bac = 	(  2.50000000000000000e-01 * 	pow ( ry2 , 2 )
 )
);
	double  f0_3y2_nv_bac ;

(f0_3y2_nv_bac = 	(  2.50000000000000000e-01 * 	pow ( ry2 , 2 )
 )
);
	double  df0_3y2_nv_bac ;

(df0_3y2_nv_bac = 	(  5.00000000000000000e-01 * ry2 )
);
	double  f0_0z2_nv_bac ;

(f0_0z2_nv_bac = 	(  2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 , 2 )
 )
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

(if1_0z2_nv_bac = 	(  1.00000000000000000e+00 + 	(  -2.50000000000000000e-01 * 	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 , 2 )
 )
 )
);
	double  f0_1z2_nv_bac ;

(f0_1z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
 )
 , 2 )
 + 	(  -2.00000000000000000e+00 * 	(  1.00000000000000000e+00 + 	(  -1.00000000000000000e+00 * rz2 )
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

(if1_1z2_nv_bac = 	(  	(  2.50000000000000000e-01 * 	pow ( rz2 , 2 )
 )
 + 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + 	pow ( rz2 , 2 )
 )
 )
 )
 )
);
	double  f0_2z2_nv_bac ;

(f0_2z2_nv_bac = 	(  -2.50000000000000000e-01 * 	(  -1.00000000000000000e+00 + 	(  	(  -2.00000000000000000e+00 * rz2 )
 + 	pow ( rz2 , 2 )
 )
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

(if1_2z2_nv_bac = 	(  2.50000000000000000e-01 * 	pow ( rz2 , 2 )
 )
);
	double  f0_3z2_nv_bac ;

(f0_3z2_nv_bac = 	(  2.50000000000000000e-01 * 	pow ( rz2 , 2 )
 )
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
}((RES)[0] = 	(  	(  	(  	(  Charge * 	(  	pow ( DELTAT , -1 )
 * 	(  	(  -1.00000000000000000e+00 * B1y_intzX1Y1Z1Z2 )
 + B1z_intyX1Y1Z2Y2 )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  2.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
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
}((RES)[1] = 	(  	(  	(  	(  Charge * 	(  	pow ( DELTAT , -1 )
 * B1x_intzX1Y1Z1Z2 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 , 2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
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
}((RES)[2] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	pow ( Tori_X0 , -1 )
 * 	(  	(  5.00000000000000000e-01 * 	(  X1 + X2 )
 )
 + XO )
 )
 )
 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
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

((JAC)[0] = 	(  	(  	(  2.50000000000000000e-01 * 	(  Mass * 	(  	(  	(  -2.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  RPL00 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  RPL00 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -2.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	(  	(  2.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	pow ( DELTAT , -2 )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  	pow ( Tori_X0 , -2 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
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
((JAC)[1] = 	(  	(  	(  5.00000000000000000e-01 * 	(  Mass * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  -2.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  RPL00 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -2.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  RPL00 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 )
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
((JAC)[2] = 	(  	(  5.00000000000000000e-01 * 	(  Mass * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  	(  -2.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  RPL00 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -2.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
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
}((JAC)[3] = 	(  	(  	(  Charge * 	(  	pow ( DELTAT , -1 )
 * B1z_inty_yX1Y1Z2Y2 )
 )
 + 	(  	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  RPL00 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -2.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + 	(  1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  RPL00 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 )
 )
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
}((JAC)[4] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( DELTA_Y , 4 )
 * 	(  	pow ( DELTAT , -4 )
 * 	(  	pow ( RPL00 , 4 )
 * 	(  	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -2.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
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
((JAC)[5] = 	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -4 )
 * 	(  	pow ( RPL00 , 2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -2.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 )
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
}((JAC)[6] = 	(  	(  	(  Charge * 	(  	pow ( DELTAT , -1 )
 * 	(  	(  -1.00000000000000000e+00 * B1y_intz_zX1Y1Z1Z2 )
 + B1z_inty_zX1Y1Z2Y2 )
 )
 )
 + 	(  -5.00000000000000000e-01 * 	(  Mass * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  	(  2.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( Tori_X0 , -1 )
 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  RPL00 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -2.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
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
}((JAC)[7] = 	(  	(  	(  Charge * 	(  	pow ( DELTAT , -1 )
 * B1x_intz_zX1Y1Z1Z2 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -4 )
 * 	(  	pow ( RPL00 , 2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 * 	(  	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -2.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 )
 )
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
}((JAC)[8] = 	(  	(  	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( DELTA_Z , 4 )
 * 	(  	pow ( DELTAT , -4 )
 * 	(  	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -2.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  Mass * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
 )
 )
 , -1.00000000000000000e+00 )
 * 	sqrt ( 	(  1.00000000000000000e+00 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_X , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * X1 )
 + X2 )
 , 2 )
 )
 )
 )
 + 	(  	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Y , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	(  	pow ( RPL00 , 2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Y1 )
 + Y2 )
 , 2 )
 )
 )
 )
 )
 + 	(  -1.00000000000000000e+00 * 	(  	pow ( DELTA_Z , 2 )
 * 	(  	pow ( DELTAT , -2 )
 * 	pow ( 	(  	(  -1.00000000000000000e+00 * Z1 )
 + Z2 )
 , 2 )
 )
 )
 )
 )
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
}}(((local_particle_head)[g])[0] = 	(  X2 + 5.00000000000000000e-01 )
);
(((local_particle_head)[g])[1] = 	(  Y2 + 5.00000000000000000e-01 )
);
(((local_particle_head)[g])[2] = 	(  Z2 + 5.00000000000000000e-01 )
);
(((local_particle_head)[g])[3] = 	(  	(  X2 - xx1 )
 / Deltat )
);
(((local_particle_head)[g])[4] = 	(  	(  Y2 - xy1 )
 / Deltat )
);
(((local_particle_head)[g])[5] = 	(  	(  Z2 - xz1 )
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

((shJ0)[	(  	(  3 * allidx )
 + 0 )
] = 	(  (shJ0)[	(  	(  3 * allidx )
 + 0 )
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

((shJ0)[	(  	(  3 * allidx )
 + 1 )
] = 	(  (shJ0)[	(  	(  3 * allidx )
 + 1 )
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

((shJ0)[	(  	(  3 * allidx )
 + 2 )
] = 	(  (shJ0)[	(  	(  3 * allidx )
 + 2 )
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
}}}{
}}
}}}{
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
	long  Gll_P9918 ;

	for ((Gll_P9918 = 0) ; 	(  Gll_P9918 < 	(  3 * 5 )
 )
 ; (Gll_P9918 = 	(  Gll_P9918 + 1 )
))
	{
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
)[Gll_P9918] = (	(  shJ0 + total_idx )
)[Gll_P9918]);
}
}}
}}
}}
}
	}else{
		0;

	 }

}(cur_frame_num = 	(  cur_frame_num + -1 )
);
	goto 	* ( (call_stack_pointer)[cur_frame_num] )
;
	beg_prog:

0;
{
	long  l1 ;

	for ((l1 = 0) ; 	(  l1 < cu_load )
 ; (l1 = 	(  l1 + 1 )
))
	{
(load0 = 1);
(use_local_particle_position = 1);
(particle_head_general = 	(  cu_cache + 	(  	(  __idy * 	(  6 * cu_cache_length )
 )
 + 	(  l1 * 6 )
 )
 )
);
(new_load = load0);
(call_sort = 0);
(global_idy_tmp = __idy);

	 call_stack_pointer[cur_frame_num]=&&LAB_TMP3;
(cur_frame_num = 	(  cur_frame_num + 1 )
);
	goto core_fun;

	LAB_TMP3:

0;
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
(load0 = new_load_tmp);
(call_sort = 0);
(particle_head_general = 	(  inoutput + 	(  grid_base_offset + 	(  6 * 	(  allgid * grid_cache_len )
 )
 )
 )
);
(new_load = load0);
(global_idy_tmp = __idy);

	 call_stack_pointer[cur_frame_num]=&&LAB_TMP4;
(cur_frame_num = 	(  cur_frame_num + 1 )
);
	goto core_fun;

	LAB_TMP4:

0;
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
