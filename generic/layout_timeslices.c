/******** layout_timeslices.c *********/
/* MIMD version 7 */
/* ROUTINES WHICH DETERMINE THE DISTRIBUTION OF SITES ON NODES */
/* NOT IN THE CURRENT TEST STREAM.  USE WITH CAUTION! */

/* This version puts entire timeslices on nodes. It requires that nt,
   the time extent, is a multiple of the number of nodes used.
   We hope this speeds up spatial FFT's

   3/29/00 EVENFIRST is the rule now. CD.
   11/16/06 Added get_logical_dimensions and get_logical_coordinates
*/

/*
   setup_layout() does any initial setup.  When it is called the
     lattice dimensions nx,ny,nz and nt have been set.
     This routine sets the global variables "sites_on_node",
     "even_sites_on_node" and "odd_sites_on_node".
   num_sites(node) returns the number of sites on a node
   node_number(x,y,z,t) returns the node number on which a site lives.
   node_index(x,y,z,t) returns the index of the site on the node - ie the
     site is lattice[node_index(x,y,z,t)].
   get_logical_dimensions() returns the machine dimensions
   get_logical_coordinates() returns the mesh coordinates of this node
   These routines will change as we change our minds about how to distribute
     sites among the nodes.  Hopefully the setup routines will work for any
     consistent choices. (ie node_index should return a different value for
     each site on the node.)
*/
#include "generic_includes.h"
#ifdef HAVE_QMP
#include <qmp.h>
#endif

static int nsquares[4];	           /* number of hypercubes in each direction */
static int machine_coordinates[4]; /* logical machine coordinates */ 
static int nslices;                /* number of timeslices per node */

void setup_layout(void)
{
    node0_printf("LAYOUT = Timeslices, options = \n");

#ifdef HAVE_QMP
    if (QMP_get_msg_passing_type() == QMP_GRID) {
        node0_printf("This layout should not be used on a grid architecture\n");
        terminate(1);
    }
#endif

    if (nt % numnodes() != 0) {
        node0_printf("LAYOUT: Can't lay out this lattice: nt is not a multiple of nummodes\n");
        terminate(1);
    }

    nslices = nt / numnodes();
    sites_on_node = nx * ny * nz * nslices;

    /* Need even number of sites per hypercube */
    if (sites_on_node % 2 != 0) {
	node0_printf("LAYOUT: Can't lay out this lattice: sites_on_node is not a multiple of 2\n");
	terminate(1);
    }

    node0_printf("ON EACH NODE %d x %d x %d x %d\n", nx, ny, nz, nslices);

    even_sites_on_node = odd_sites_on_node = sites_on_node / 2;

    /* Define geometry in case someone asks */
    nsquares[XUP] = 1;
    nsquares[YUP] = 1;
    nsquares[ZUP] = 1;
    nsquares[TUP] = numnodes();

    machine_coordinates[XUP] = 0;
    machine_coordinates[YUP] = 0;
    machine_coordinates[ZUP] = 0;
    machine_coordinates[TUP] = mynode();
}

int node_number(int x, int y, int z, int t)
{
    return t / nslices;
}

size_t node_index(int x, int y, int z, int t)
{
    const int tr = t % nslices;
    const int i = x + nx * (y + ny * (z + nz * tr));

    if ((x + y + z + t) % 2 == 0) {	/* even site */
	return i / 2;
    } else {
	return (i + sites_on_node) / 2;
    }
}

size_t num_sites(int node)
{
    return sites_on_node;
}

const int *get_logical_dimensions(void)
{
  return nsquares;
}

const int *get_logical_coordinate(void)
{
  return machine_coordinates;
}
