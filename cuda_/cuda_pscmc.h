#include "pubdefs.h"

int  cuda_pscmc_get_local_len ();
void *  cuda_pscmc_get_h_data (cuda_pscmc_mem *  pm ,void * *  h_data );
int  cuda_pscmc_get_env_len (size_t *  l );
int  cuda_pscmc_flush (cuda_pscmc_env *  pe );
int  cuda_pscmc_mem_init (cuda_pscmc_env *  pe ,cuda_pscmc_mem *  pm ,int  type ,size_t  len );
int  cuda_pscmc_mem_destroy (cuda_pscmc_mem *  pm );
int  cuda_pscmc_mem_sync_h2d (cuda_pscmc_mem *  pm );
int  cuda_pscmc_mem_sync_d2h (cuda_pscmc_mem *  pm );
int  cuda_pscmc_env_init (cuda_pscmc_env *  pe ,int  dev_num ,void *  fv );
size_t  cuda_pscmc_mem_get_num (cuda_pscmc_mem *  pm );
