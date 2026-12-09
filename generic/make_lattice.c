/******** make_lattice.c *********/

/* Common to most applications */

/* 1. Allocates space for the lattice fields, as specified by the
      application site structure.  Fills in coordinates, parity, index.
   2. Allocates gen_pt pointers for gather results 
   3. Initializes site-based random number generator, if specified
      by macro SITERAND */

#include "generic_includes.h"
#include <defines.h>                 /* For SITERAND */

#ifdef HAVE_QUDA
#include "../include/generic_quda.h"
#endif

void make_lattice(void)
{
  const int this_node = mynode();
  int status = 0;

  /* allocate space for lattice, fill in parity, coordinates and index */
  node0_printf("Mallocing %.1f MBytes per node for lattice\n",
	       (double)sites_on_node * sizeof(site)/1e6);

#ifdef HAVE_QUDA
  initialize_quda();
  lattice = (site *)qudaAllocatePinned( sites_on_node * (size_t) sizeof(site) );
#else
  lattice = (site *)malloc(sites_on_node * (size_t)sizeof(site));
#endif

  if (lattice == NULL) {
    printf("NODE %d: no room for lattice\n", this_node);
    status = 1;
  }
  g_intsum(&status);
  if (status) terminate(0);

  /* WARNING:
   * The next line may get the process killed by the OS
   * in case of memory oversubscription, so this line
   * makes sure it happens early to avoid ugly,
   * random looking experiences at a later point in time.
   **/
  memset(lattice, 0, sites_on_node * (size_t)sizeof(site));

  /* Allocate address vectors */
  for(int i = 0; i < N_POINTERS; i++){
    gen_pt[i] = (char **)malloc(sites_on_node * (size_t)sizeof(char *));
    if (gen_pt[i] == NULL) {
      status = 1;
    } else {
      memset(gen_pt[i], 0, sites_on_node * (size_t)sizeof(char*));
    }
  }

  if (status) printf("NODE %d: no room for pointer vector\n", this_node);
  g_intsum(&status);
  if (status) terminate(0);

  /* initialize the site elements */
  for(int t=0;t<nt;t++)for(int z=0;z<nz;z++)for(int y=0;y<ny;y++)for(int x=0;x<nx;x++){
    if (node_number(x,y,z,t) == this_node) {

      const int i = node_index(x,y,z,t);
      lattice[i].x=x;	lattice[i].y=y;	lattice[i].z=z;	lattice[i].t=t;
      lattice[i].index = x+nx*(y+ny*(z+nz*t));
      if( (x+y+z+t)%2 == 0)lattice[i].parity=EVEN;
      else	         lattice[i].parity=ODD;
    }
  }
#ifdef SITERAND
  initialize_site_prn_from_seed(iseed);
#endif

}

void free_lattice(void)
{
  for(int i=0;i<N_POINTERS;i++) {
    if (gen_pt[i] != NULL) {
      free(gen_pt[i]);
      gen_pt[i] = NULL;
    }
  }

  if (lattice != NULL) {
#ifdef HAVE_QUDA
    qudaFreePinned(lattice);
#else
    free(lattice);
#endif
    lattice = NULL;
  }
}
