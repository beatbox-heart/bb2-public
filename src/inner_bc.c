/**
 * Copyright (C) (2010-2026) Vadim Biktashev, Irina Biktasheva et al. 
 * (see ../AUTHORS for the full list of contributors)
 *
 * This file is part of Beatbox.
 *
 * Beatbox is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Beatbox is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with Beatbox.  If not, see <http://www.gnu.org/licenses/>.
 */

/* Modify the on-grid diff weights for an Ohmic inner boundary, */
/* with the correction by boundary slope. */
/* Works in sequential and MPI modes; void points are neutral in the */
/* slope estimate. Slope correction is implemented only in 2D. */
/* Two ways of use:							*/
/* - with w0..w1: modifies the weights kept in these layers by a diff	*/
/*   device, when this device runs (e.g. at creation with advance=1);	*/
/* - without w0..w1, with target=name1,name2,...: does nothing by itself,	*/
/*   and has no space of its own, but registers itself as a modifier of	*/
/*   the named devices (diff, diffsi, elliptic), defined before it; they	*/
/*   apply it, by inner_bc_apply_all(), whenever they compute their	*/
/*   weights, see inner_bc.h and diffweights_code.h.			*/

#if MPI
#include <mpi.h>
#endif

#include <math.h>
#include <assert.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "system.h"
#include "beatbox.h"
#include "state.h"
#include "device.h"
#include "bikt.h"
#include "qpp.h"

#include "diffweights.h"		/* stencils and their constants, as in diff */
#include "inner_bc.h"

typedef struct {
  int v0;				/* indicator layers */
  real c0, c1;				/* indicator constants */
  PAR(real,Sigma);			/* Conductivity across the boundary (SI: m/s) */
  real hx;				/* Space step (SI: m) */
  int manypoint; 			/* == NINEPOINT, NINETEENPT in ezdiff < ezspiral, ezscroll */ 
  int nnb;				/* Num of neighbours in the stencil: 3, 5 or 9 */
  int w0, w1;				/* Layers range to keep the stencil weights; -1 if a modifier */
  char target[MAXSTRLEN];		/* Names of the devices modified, if a modifier */
  int ntargets;				/* .., their number */
  int hx_warned;			/* Whether the warning about different hx has been given */
  int check_positivity;			/* Report points with positive central weight */
  int enforce_positivity;		/* Remove their negative links to make them non-positive */
} STR;

/* A point whose weights are to be modified */
typedef struct {
  INT x, y, z;				/* its coordinates */
  real *X;				/* its nnb weights, in the order of the enums of diffweights.h */
} ibc_point;

/* Value of a byte field at a point, for prepare_halo_field() */
typedef unsigned char (*halo_fn)(INT x, INT y, INT z, const void *ctx);

/* Report a point with positive central weight, with its stencil laid out as on the grid */
static void report_bad(const ibc_point *P, int manypoint, const char *who)
{
#define W(qq) ((double)(P->X[qq]))
  URGENT_MESSAGE("\n/* #%d t=%ld inner_bc%s: bad point (%ld,%ld,%ld) W=\n",
		 mpi_rank,(long)t,who,(long)P->x,(long)P->y,(long)P->z);
  switch (dim) {
  case 1:
    URGENT_MESSAGE("%g\t%g\t%g\n",W(i1m),W(i10),W(i1p));
    break;
  case 2:
    if (manypoint)
      URGENT_MESSAGE("%g\t%g\t%g\n%g\t%g\t%g\n%g\t%g\t%g\n",
		     W(m2mp),W(m20p),W(m2pp),
		     W(m2m0),W(m200),W(m2p0),
		     W(m2mm),W(m20m),W(m2pm));
    else
      URGENT_MESSAGE("%g\t%g\t%g\n%g\t%g\t%g\n%g\t%g\t%g\n",
		     0.0,W(i20p),0.0,
		     W(i2m0),W(i200),W(i2p0),
		     0.0,W(i20m),0.0);
    break;
  }
  URGENT_MESSAGE(" The central weight is positive: %g, which will cause numerical instability. */\n",W(0));
#undef W
}

static unsigned char indicator_class(real value, real c0, real c1)
{
  if (value==c0) return 1;
  if (value==c1) return 2;
  return 0;
}

/* Void points are neutral in the slope estimate, whatever their indicator */
static unsigned char point_class(INT x, INT y, INT z, int v0, real c0, real c1)
{
  if (!istissue(x,y,z)) return 0;
  return indicator_class(New[ind(x,y,z,v0)],c0,c1);
}

#if MPI
/* The indicator class of a point, as a halo_fn */
static unsigned char indicator_fn(INT x, INT y, INT z, const void *ctx)
{
  const STR *S=(const STR *)ctx;
  return point_class(x,y,z,S->v0,S->c0,S->c1);
}
#endif

/* Number of the point in local memory, halo included */
#define pind(x,y,z) (ind(x,y,z,0)/vmax)

#if MPI
/* The flag of a bad point, from the array of such flags in local memory, as a halo_fn */
static unsigned char bad_fn(INT x, INT y, INT z, const void *ctx)
{
  const unsigned char *bad=(const unsigned char *)ctx;
  return bad[pind(x,y,z)];
}
#endif

#if MPI
/* kslope reaches two cells beyond a local subdomain, including diagonals. */
static size_t indicator_index(INT x, INT y, INT xmin, INT ymin, size_t ystride)
{
  return (size_t)(x-(xmin-2))*ystride + (size_t)(y-(ymin-2));
}

/* Absolute boundary points are stored, as halo, by the process owning
   the adjacent interior points, so clamp them into the interior first. */
static INT clamp_to_interior(INT q, INT qmin, INT qmax)
{
  if (q<qmin) return qmin;
  if (q>qmax-1) return qmax-1;
  return q;
}

static int indicator_owner(INT x, INT y, INT z)
{
  long ix, iy, iz;
  ix=iy=iz=-1;
  if (x<0 || y<0 || z<0) return NORANK;
  if ((size_t)x>=xmax || (size_t)y>=ymax || (size_t)z>=zmax) return NORANK;
  x=clamp_to_interior(x,ONE,(INT)xmax-ONE);
  y=clamp_to_interior(y,TWO,(INT)ymax-TWO);
  z=clamp_to_interior(z,TRI,(INT)zmax-TRI);
  for (long i=0;i<mpi_nx;i++) {
    if (all_xmin[i]<=(size_t)x && (size_t)x<all_xmax[i]) {ix=i; break;}
  }
  for (long i=0;i<mpi_ny;i++) {
    if (all_ymin[i]<=(size_t)y && (size_t)y<all_ymax[i]) {iy=i; break;}
  }
  for (long i=0;i<mpi_nz;i++) {
    if (all_zmin[i]<=(size_t)z && (size_t)z<all_zmax[i]) {iz=i; break;}
  }
  if (ix<0 || iy<0 || iz<0) return NORANK;
  return ProcessRank[sind(ix,iy,iz)];
}

/* A byte field over the local subdomain with two cells of halo around it,	*/
/* in 1D and 2D: the values fn(x,y,z,ctx) of the owners of the points.	*/
/* Collective over ALL_ACTIVE_PROCS. Used for the indicator classes, and	*/
/* for the flags of bad points, which may be in the device's own arrays	*/
/* rather than in the grid layers, so haloSwap() would not do.		*/
static void prepare_halo_field(halo_fn fn, const void *ctx,
                               unsigned char **indicator,
                               size_t *ystride)
{
  int nranks, total_send=0, total_recv=0;
  int *send_counts, *recv_counts, *send_displs, *recv_displs;
  int *coord_send_counts, *coord_recv_counts;
  int *coord_send_displs, *coord_recv_displs, *cursor;
  long *coords_send, *coords_recv;
  size_t *destinations;
  unsigned char *values_send, *values_recv;
  unsigned char *field;
  size_t nx=(size_t)(local_xmax-local_xmin);
  size_t ny=(size_t)(local_ymax-local_ymin);
  size_t field_x, field_y, field_size;
  INT xmin=(INT)local_xmin, ymin=(INT)local_ymin, z=(INT)local_zmin;

  if (nx>SIZE_MAX-4 || ny>SIZE_MAX-4)
    ABORT("inner_bc halo dimensions overflow\n");
  field_x=nx+4;
  field_y=ny+4;
  if (field_x && field_y>SIZE_MAX/field_x)
    ABORT("inner_bc halo size overflows\n");
  field_size=field_x*field_y;
  field=calloc(field_size,sizeof(*field));
  if (!field) ABORT("Could not allocate inner_bc halo field\n");
  *ystride=field_y;
  *indicator=field;

  for (INT x=xmin;x<(INT)local_xmax;x++) {
    for (INT y=ymin;y<(INT)local_ymax;y++) {
      field[indicator_index(x,y,xmin,ymin,field_y)] =
        fn(x,y,z,ctx);
    }
  }

  MPIDO(MPI_Comm_size(ALL_ACTIVE_PROCS,&nranks),
        "Couldn't get active process count for inner_bc.");
  send_counts=calloc(nranks,sizeof(*send_counts));
  recv_counts=calloc(nranks,sizeof(*recv_counts));
  send_displs=calloc(nranks,sizeof(*send_displs));
  recv_displs=calloc(nranks,sizeof(*recv_displs));
  coord_send_counts=calloc(nranks,sizeof(*coord_send_counts));
  coord_recv_counts=calloc(nranks,sizeof(*coord_recv_counts));
  coord_send_displs=calloc(nranks,sizeof(*coord_send_displs));
  coord_recv_displs=calloc(nranks,sizeof(*coord_recv_displs));
  cursor=calloc(nranks,sizeof(*cursor));
  if (!send_counts || !recv_counts || !send_displs || !recv_displs ||
      !coord_send_counts || !coord_recv_counts ||
      !coord_send_displs || !coord_recv_displs || !cursor)
    ABORT("Could not allocate inner_bc halo exchange metadata\n");

  for (INT x=xmin-2;x<(INT)local_xmax+2;x++) {
    for (INT y=ymin-2;y<(INT)local_ymax+2;y++) {
      if (x>=xmin && x<(INT)local_xmax &&
          y>=ymin && y<(INT)local_ymax) continue;
      int owner=indicator_owner(x,y,z);
      if (owner==mpi_rank) { /* absolute boundary point in own halo */
        field[indicator_index(x,y,xmin,ymin,field_y)] =
          fn(x,y,z,ctx);
      } else if (owner>=0) {
        if (send_counts[owner]==INT_MAX)
          ABORT("Too many inner_bc halo requests for one rank\n");
        send_counts[owner]++;
      }
    }
  }

  MPIDO(MPI_Alltoall(send_counts,1,MPI_INT,recv_counts,1,MPI_INT,
                     ALL_ACTIVE_PROCS),
        "Couldn't exchange inner_bc halo request counts.");
  for (int rank=0;rank<nranks;rank++) {
    if (send_counts[rank]>INT_MAX/2 || recv_counts[rank]>INT_MAX/2)
      ABORT("Too many inner_bc halo requests for MPI_Alltoallv\n");
    if (total_send>INT_MAX-send_counts[rank] ||
        total_recv>INT_MAX-recv_counts[rank])
      ABORT("inner_bc halo request count exceeds MPI limits\n");
    send_displs[rank]=total_send;
    recv_displs[rank]=total_recv;
    coord_send_displs[rank]=2*total_send;
    coord_recv_displs[rank]=2*total_recv;
    total_send+=send_counts[rank];
    total_recv+=recv_counts[rank];
    coord_send_counts[rank]=2*send_counts[rank];
    coord_recv_counts[rank]=2*recv_counts[rank];
  }

  coords_send=calloc(total_send?2*(size_t)total_send:1,sizeof(*coords_send));
  coords_recv=calloc(total_recv?2*(size_t)total_recv:1,sizeof(*coords_recv));
  destinations=calloc(total_send?total_send:1,sizeof(*destinations));
  values_send=calloc(total_recv?total_recv:1,sizeof(*values_send));
  values_recv=calloc(total_send?total_send:1,sizeof(*values_recv));
  if (!coords_send || !coords_recv || !destinations ||
      !values_send || !values_recv)
    ABORT("Could not allocate inner_bc halo exchange buffers\n");
  memcpy(cursor,send_displs,(size_t)nranks*sizeof(*cursor));

  for (INT x=xmin-2;x<(INT)local_xmax+2;x++) {
    for (INT y=ymin-2;y<(INT)local_ymax+2;y++) {
      if (x>=xmin && x<(INT)local_xmax &&
          y>=ymin && y<(INT)local_ymax) continue;
      int owner=indicator_owner(x,y,z);
      if (owner>=0 && owner!=mpi_rank) {
        int pos=cursor[owner]++;
        coords_send[2*(size_t)pos]=x;
        coords_send[2*(size_t)pos+1]=y;
        destinations[pos]=indicator_index(x,y,xmin,ymin,field_y);
      }
    }
  }

  MPIDO(MPI_Alltoallv(coords_send,coord_send_counts,coord_send_displs,MPI_LONG,
                      coords_recv,coord_recv_counts,coord_recv_displs,MPI_LONG,
                      ALL_ACTIVE_PROCS),
        "Couldn't exchange inner_bc halo coordinates.");
  for (int i=0;i<total_recv;i++) {
    INT x=coords_recv[2*(size_t)i];
    INT y=coords_recv[2*(size_t)i+1];
    if (indicator_owner(x,y,z)!=mpi_rank)
      ABORT("Invalid remote coordinate in inner_bc halo request: (%ld,%ld)\n",
            (long)x,(long)y);
    values_send[i]=fn(x,y,z,ctx);
  }
  MPIDO(MPI_Alltoallv(values_send,recv_counts,recv_displs,MPI_UNSIGNED_CHAR,
                      values_recv,send_counts,send_displs,MPI_UNSIGNED_CHAR,
                      ALL_ACTIVE_PROCS),
        "Couldn't exchange inner_bc halo values.");
  for (int i=0;i<total_send;i++) field[destinations[i]]=values_recv[i];

  free(values_recv);
  free(values_send);
  free(destinations);
  free(coords_recv);
  free(coords_send);
  free(cursor);
  free(coord_recv_displs);
  free(coord_send_displs);
  free(coord_recv_counts);
  free(coord_send_counts);
  free(recv_displs);
  free(send_displs);
  free(recv_counts);
  free(send_counts);
}
#endif

static unsigned char kslope_sample(INT x, INT y, INT z, INT v0,
                                   real ca, real cb,
                                   const unsigned char *indicator,
                                   size_t ystride, INT xmin, INT ymin)
{
#if MPI
  if (indicator)
    return indicator[indicator_index(x,y,xmin,ymin,ystride)];
#else
  (void)indicator;
  (void)ystride;
  (void)xmin;
  (void)ymin;
#endif
  return point_class(x,y,z,v0,ca,cb);
}

/* Currently only 1D and 2D implemented so z1=z2 always */
static real kslope (INT x1, INT y1, INT z1, INT x2, INT y2, INT z2,
                    INT v0, real ca, real cb, int manypoint,
                    const unsigned char *indicator, size_t ystride,
                    INT xmin, INT ymin)
{
  unsigned char c1, c2, thisv;
  unsigned char v1=kslope_sample(x1,y1,z1,v0,ca,cb,indicator,ystride,xmin,ymin);
  unsigned char v2=kslope_sample(x2,y2,z2,v0,ca,cb,indicator,ystride,xmin,ymin);
  real Q;
  real Sx, Sy, S, dx, dy;
  long x, y, X, Y, N;
  real alpha, p, q, k, cosalpha, sinalpha;
  
  if (dim==1) return 1.0;	/* a 1D boundary is a point; the link is always normal to it */
  ASSERT(dim==2);	/* do 3D later */
  ASSERT(z1==z2);
  ASSERT((x1!=x2) || (y1!=y2));
  
  if (v1==1 || v1==2) c1=v1;
  else ABORT("New[(x1=%ld,y1=%ld,z1=%ld,v0=%ld)] is neither %g nor %g\n",
	     (long)x1,(long)y1,(long)z1,(long)v0,ca,cb);
  
  if (v2==1 || v2==2) c2=v2;
  else ABORT("New[(x2=%ld,y2=%ld,z2=%ld,v0=%ld)] is neither %g nor %g\n",
	     (long)x2,(long)y2,(long)z2,(long)v0,ca,cb);

  S=Sx=Sy=0.0;
  N=X=Y=0;
  
#define account(dx,dy)				\
  x=x1+dx; y=y1+dy;				\
  thisv=kslope_sample(x,y,z1,v0,ca,cb,indicator,ystride,xmin,ymin); \
  Q=(thisv==c1)?1:(thisv==c2)?(-1):0;		\
  N++; X+=x; Y+=y; S+=Q; Sx+=Q*x; Sy+=Q*y;
  account(+1,0); 
  account(-1,0); 
  account(0,+1); 
  account(0,-1); 
  account(+1,+1); 
  account(+1,-1); 
  account(-1,+1); 
  account(-1,-1); 
#undef account
#define account(dx,dy)				\
  x=x2+dx; y=y2+dy;				\
  thisv=kslope_sample(x,y,z2,v0,ca,cb,indicator,ystride,xmin,ymin); \
  Q=(thisv==c1)?1:(thisv==c2)?(-1):0;		\
  N++; X+=x; Y+=y; S+=Q; Sx+=Q*x; Sy+=Q*y;
  account(+1,0); 
  account(-1,0); 
  account(0,+1); 
  account(0,-1); 
  account(+1,+1); 
  account(+1,-1); 
  account(-1,+1); 
  account(-1,-1); 
#undef account

  ASSERT(N>0);
  dx=fabs(Sx-X*S/N);
  dy=fabs(Sy-Y*S/N);
  /* ASSERT(dx!=0 || dy!=0); */
  if (dx==0 && dy==0) { /* fallback to the normal as the connecting line */
    MESSAGE("/* (x1,y1)=(%ld,%ld), (x2,y2): (%ld,%ld): zero dipole; fallback to straight line */\n",
	    (long)x1,(long)y1,(long)x2,(long)y2);
    dx=1.0*labs(x2-x1);
    dy=1.0*labs(y2-y1);
    alpha=atan2(dy,dx);
  } else {
    alpha=atan2(dy,dx);
  }

  /* alpha=atan2(dy,dx); */
  if (manypoint) {
    p=foursixths;
    q=sixth;
  } else {
    p=1.0;
    q=0.0;
  }
  cosalpha=cos(alpha);
  sinalpha=sin(alpha);
  k=1.0/(p*(cosalpha+sinalpha)+2*q*fmax(cosalpha,sinalpha));
  Debug("kslope:\t%d\t%d\t%d\t%d\t%g\t%g\t%g\t%g\n",x1,y1,x2,y2,dx,dy,alpha,k);
  return k;
}

/****************/
/* Points and their weights */
#define FOR_ALL_POINTS for (ip=0;ip<np;ip++) if ((x=pts[ip].x),(y=pts[ip].y),(z=pts[ip].z),(X=pts[ip].X),1)

/****************/
/* Modify the weights X of the points pts[np], wherever their links cross	*/
/* the inner boundary. Collective over ALL_ACTIVE_PROCS in MPI, so must be	*/
/* called by all processes, with np=0 if they have no points. If claimed is	*/
/* not NULL, it has nnb flags for each point, of the links modified by the	*/
/* earlier modifiers of the device client; the links modified here are	*/
/* flagged by mark, the number of this modifier in client's list, from 1.	*/
/* Returns 1 on success, 0 on failure.						*/
static int ibc_adjust(STR *S, ibc_point *pts, size_t np,
		      unsigned char *claimed, int mark, const Device *client)
{
  DEVICE_CONST(int,v0);
  DEVICE_CONST(real,c0);
  DEVICE_CONST(real,c1);
  DEVICE_CONST(real,hx);
  DEVICE_PAR(real,Sigma);
  DEVICE_CONST(int,manypoint);
  DEVICE_CONST(int,nnb);
  size_t ip;
  INT x, y, z;
  real *X;
  int nn=0;
  long nconflict=0;			/* number of links claimed by an earlier modifier */
  long conflict[6];			/* .., the ends of the first of them */
  int other=0;				/* .., the number of that modifier, from 1 */

  unsigned char *indicator=NULL;
  size_t indicator_ystride=0;
#if MPI
  prepare_halo_field(indicator_fn,S,&indicator,&indicator_ystride);
#endif

  /* Currently only 1D and 2D implemented so dz=0 always */
  /* NB the indicator from kslope_sample, not New: its halo corners may be */
  /* stale next to empty subdomains */
#define adjust(dx,dy,dz,qq,wgt)						\
  if (isTissue(x+dx,y+dy,z+dz)) {					\
    unsigned char cls0=kslope_sample(x,y,z,v0,c0,c1,			\
      indicator,indicator_ystride,local_xmin,local_ymin);		\
    unsigned char cls1=kslope_sample(x+dx,y+dy,z+dz,v0,c0,c1,		\
      indicator,indicator_ystride,local_xmin,local_ymin);		\
    if ((cls0==1 && cls1==2) || (cls0==2 && cls1==1)) {			\
      real k=kslope(x,y,z,x+dx,y+dy,z+dz, v0, c0, c1, manypoint,		\
                   indicator,indicator_ystride,local_xmin,local_ymin);	\
      real awgt=wgt*k;							\
      if (claimed) claim(qq,dx,dy,dz);					\
      X[0]+=(X[qq]-awgt);	/* the central weight keeps zero row sum */ \
      X[qq]=awgt;							\
      nn++;								\
    }									\
  }
  /* A link modified by two modifiers of the same device: the result would depend	*/
  /* on their order. The first such link is reported after all points, as in MPI	*/
  /* it may be in some subdomains only, and the error must be on all processes.	*/
#define claim(qq,dx,dy,dz) {						\
    unsigned char *c=claimed+ip*(size_t)nnb+(qq);			\
    if (*c && !nconflict++) {						\
      long l[6]={(long)x,(long)y,(long)z,(long)(x+dx),(long)(y+dy),(long)(z+dz)}; \
      memcpy(conflict,l,sizeof(l));					\
      other=*c;								\
    }									\
    *c=(unsigned char)mark;						\
  }
#define w(qq) (X[qq])

  switch(dim) {
  case 1: {
    real wgt=Sigma/hx;
    FOR_ALL_POINTS {
      nn=0;
      adjust(+1,0,0,i1p,wgt);
      adjust(-1,0,0,i1m,wgt);
      if (nn) Debug("%s.%d: (%ld,%ld,%ld): %d\n",__FILE__,__LINE__,(long)x,(long)y,(long)z,nn);
    }
  } break; /* case 1 */
  case 2: {
    if (manypoint==0) {
      real wgt=Sigma/hx;
      FOR_ALL_POINTS {
	nn=0;
	adjust(+1,0,0,i2p0,wgt);
	adjust(-1,0,0,i2m0,wgt);
	adjust(0,+1,0,i20p,wgt);
	adjust(0,-1,0,i20m,wgt);
	if (nn) Debug("%s.%d: (%ld,%ld,%ld): %d\n",__FILE__,__LINE__,(long)x,(long)y,(long)z,nn);
	if (debug && nn>1) fprintf(debug,
	      "\t%.6f\t%.6f\t%.6f\n"
	      "\t%.6f\t%.6f\t%.6f\n"
	      "\t%.6f\t%.6f\t%.6f\n",
              0.0,       w(i20p), 0.0,
              w(i2m0),   w(i200), w(i2p0),
              0.0,       w(i20m), 0.0
	);
      }
    } else {
      real swgt=foursixths*Sigma/hx;
      real dwgt=sixth*Sigma/hx;
      FOR_ALL_POINTS {
	nn=0;
	adjust(+1,0,0,m2p0,swgt);
	adjust(-1,0,0,m2m0,swgt);
	adjust(0,+1,0,m20p,swgt);
	adjust(0,-1,0,m20m,swgt);
	adjust(+1,+1,0,m2pp,dwgt);
	adjust(+1,-1,0,m2pm,dwgt);
	adjust(-1,+1,0,m2mp,dwgt);
	adjust(-1,-1,0,m2mm,dwgt);
	if (nn) Debug("%s.%d: (%ld,%ld,%ld): %d\n",__FILE__,__LINE__,(long)x,(long)y,(long)z,nn);
	if (debug && nn>1) fprintf(debug,
	      "\t%.6f\t%.6f\t%.6f\n"
	      "\t%.6f\t%.6f\t%.6f\n"
	      "\t%.6f\t%.6f\t%.6f\n",
	      w(m2mp), w(m20p), w(m2pp),
	      w(m2m0), w(m200), w(m2p0),
	      w(m2mm), w(m20m), w(m2pm)
	);
      }
    }
  } break; /* case 2 */
  case 3: {
    /* TBD */
    EXPECTED_ERROR("unexpected dimension %d",dim);
  } break; /* case 3 */
  default:
    EXPECTED_ERROR("unexpected dimension %d",dim);
    break;
  } /* switch dim */
#undef adjust
#undef claim
#undef w

#if MPI
  free(indicator);
#endif

  /* Any conflict, on any process, is an error on all processes */
  if (claimed) {
    long nall=nconflict;
#if MPI
    MPIDO(MPI_Allreduce(&nconflict,&nall,1,MPI_LONG,MPI_SUM,ALL_ACTIVE_PROCS),
	  "Couldn't sum up inner_bc conflicts.");
#endif
    if (nconflict)
      URGENT_MESSAGE("\n/* #%d: the link (%ld,%ld,%ld)-(%ld,%ld,%ld) of device '%s' is at the inner\n"
		     "   boundaries of both inner_bc '%s' and inner_bc '%s' */\n",mpi_rank,
		     conflict[0],conflict[1],conflict[2],conflict[3],conflict[4],conflict[5],
		     client->n,client->modifiers[other-1]->n,client->modifiers[mark-1]->n);
    if (nall)
      EXPECTED_ERROR("%ld weight(s) of device '%s' are of links at the inner boundaries of more\n"
		     "than one of its inner_bc modifiers, so the result would depend on their order\n",
		     nall,client->n);
  }
  return 1;
} /* ibc_adjust */

/****************/
/* Positivity of the central weights of the points pts[np], after all the	*/
/* modifications: check if check_positivity, enforce if enforce_positivity.	*/
/* manypoint tells the stencil: 9 points in 2D if 1, 5 if 0. With w0>=0, the	*/
/* weights are in layers w0.. of the grid, and the positivity flags of all	*/
/* tissue points are taken from there; otherwise only from pts. Collective	*/
/* over ALL_ACTIVE_PROCS in MPI, as ibc_adjust(). who is inserted after	*/
/* "inner_bc" in the diagnostic messages: empty with w0>=0, otherwise naming	*/
/* the device whose weights are modified. Returns 1 on success, 0 on failure.	*/
static int ibc_positivity(ibc_point *pts, size_t np, int w0, int manypoint,
			  int check_positivity, int enforce_positivity, const char *who)
{
  size_t ip;
  INT x, y, z;
  real *X;
  /* Positivity of the central weights.						*/
  /* An anisotropic stencil has negative (cross-derivative) links, normally	*/
  /* outweighed by the positive links to the orthogonal neighbours. Replacing	*/
  /* the links across the boundary by the weak Ohmic ones may leave a point	*/
  /* with negative links uncompensated, so its central weight becomes positive	*/
  /* and the scheme locally anti-diffusive, i.e. unstable.			*/
  /* Enforcement zeroes all negative links of such points, from both ends:	*/
  /* a link is removed if either of its ends is bad. Each row keeps zero sum,	*/
  /* the bad rows become diagonally dominant, and the operator stays symmetric	*/
  /* if it was. Removing a negative link from a symmetric operator can only	*/
  /* decrease its eigenvalues, so this never makes stability worse.		*/
  /* With the weights in layers, all tissue points with weights there are	*/
  /* checked as both ends of the links; otherwise only the points pts, and a	*/
  /* neighbour not among them is taken as not bad.				*/
  if (check_positivity || enforce_positivity) {
    int off[a3nnb][3];			/* neighbours' displacements */
    int nnb=diff_stencil_offsets(0,manypoint,dim,off); /* stencil size */
    unsigned char *bad=NULL;		/* flags of bad points in local memory, halo included */
    long nbad=0, nlinks=0;		/* counters of bad points and zeroed weights */
    INT xx, yy, zz;
    /* First pass: flag the bad points before any enforcement, */
    /* so that both ends of a link see the same flags */
    CALLOC(bad,xlen*ylen*zlen,sizeof(unsigned char));
    if (w0>=0) {
#if MPI
      /* own points; the halo comes from their owners */
      for (xx=(INT)local_xmin;xx<(INT)local_xmax;xx++)
	for (yy=(INT)local_ymin;yy<(INT)local_ymax;yy++)
	  for (zz=(INT)local_zmin;zz<(INT)local_zmax;zz++)
#else
      for (xx=(INT)local_xmin-ONE;xx<(INT)local_xmax+ONE;xx++)
	for (yy=(INT)local_ymin-TWO;yy<(INT)local_ymax+TWO;yy++)
	  for (zz=(INT)local_zmin-TRI;zz<(INT)local_zmax+TRI;zz++)
#endif
	    bad[pind(xx,yy,zz)]=(isTissue(xx,yy,zz) && New[ind(xx,yy,zz,w0)]>0);
    } else {
      FOR_ALL_POINTS bad[pind(x,y,z)]=(X[0]>0);
    }
#if MPI
    unsigned char *badfield=NULL;	/* the same with the halo from the owners */
    size_t bad_ystride=0;
    prepare_halo_field(bad_fn,bad,&badfield,&bad_ystride);
#define BAD(x,y,z) (badfield[indicator_index((x),(y),(INT)local_xmin,(INT)local_ymin,bad_ystride)])
#else
#define BAD(x,y,z) (bad[pind(x,y,z)])
#endif
    /* Second pass: report and enforce at the points */
    FOR_ALL_POINTS {
      if (BAD(x,y,z)) {
	nbad++;
	if (check_positivity) report_bad(pts+ip,manypoint,who);
      }
      if (enforce_positivity) {
	int nb;
	for (nb=1;nb<nnb;nb++) {
	  real *pw=X+nb;
	  if (*pw<0 && (BAD(x,y,z) || BAD(x+off[nb][0],y+off[nb][1],z+off[nb][2]))) {
	    X[0]+=*pw;			/* keep zero row sum */
	    *pw=0;
	    nlinks++;
	  }
	}
      }
    }
#undef BAD
    FREE(bad);
#if MPI
    free(badfield);
    {
      long nloc[2]={nbad,nlinks}, nall[2];
      MPIDO(MPI_Allreduce(nloc,nall,2,MPI_LONG,MPI_SUM,ALL_ACTIVE_PROCS),
	    "Couldn't sum up inner_bc positivity counters.");
      nbad=nall[0];
      nlinks=nall[1];
    }
#endif
    if (nbad)
      MESSAGE("\n/* t=%ld inner_bc%s: %ld points with positive central weight%s */\n",
	      (long)t,who,nbad,enforce_positivity?" found":"; consider enforce_positivity=1");
    if (nlinks)
      MESSAGE("/* t=%ld inner_bc%s: %ld negative weights zeroed to enforce positivity */\n",
	      (long)t,who,nlinks);
  } /* if check_positivity || enforce_positivity */
  return 1;
} /* ibc_positivity */

/****************/
/* With the weights in layers w0..w1: modify them at the points of this device */
RUN_HEAD(inner_bc)
{
  DEVICE_CONST(int,w0);
  ibc_point *pts=NULL;
  size_t np=0;
  if (w0<0) return 1;	/* a modifier of other devices; nothing to do by itself */
  /* The modification is collective; only processes with device points have pts. */
#if MPI
  if (s.runHere) {
#else
  { /* s.runHere is not set in sequential mode */
#endif
    size_t npmax=s.listpoints?s.np:(size_t)(s.x1-s.x0+1)*(size_t)(s.y1-s.y0+1)*(size_t)(s.z1-s.z0+1);
    if (npmax) CALLOC(pts,npmax,sizeof(ibc_point));
#define COMMANDS				\
    pts[np].x=*x;				\
    pts[np].y=*y;				\
    pts[np].z=*z;				\
    pts[np].X=New+ind(*x,*y,*z,w0);		\
    np++;
    DO_FOR_ALL_POINTS;
#undef COMMANDS
    (void)u;
  }
  if (!ibc_adjust(S,pts,np,NULL,0,NULL)) return 0;
  if (S->check_positivity || S->enforce_positivity)
    if (!ibc_positivity(pts,np,w0,S->manypoint,S->check_positivity,S->enforce_positivity,"")) return 0;
  FREE(pts);
}
RUN_TAIL(inner_bc)

DESTROY_HEAD(inner_bc)
DESTROY_TAIL(inner_bc)

/* The run functions of the devices whose weights may be modified */
PROC(run_diff);
PROC(run_diffsi);
PROC(run_elliptic);

/* Register the device self as a modifier of the device named name: the latest	*/
/* device with this name created before self, which must compute diff weights.	*/
/* Returns 1 on success, 0 on failure.						*/
static int register_target(Device *self, const char *name)
{
  int i, m;
  Device *d=NULL;
  for (i=idev-1;i>=0;i--) if (0==strcmp(dev[i].n,name)) {d=dev+i; break;}
  if (!d)
    EXPECTED_ERROR("no device named '%s' given as target=%s; it must be defined before this device\n",
		   name,name);
  if (d->p!=(Proc *)run_diff && d->p!=(Proc *)run_diffsi && d->p!=(Proc *)run_elliptic)
    EXPECTED_ERROR("device '%s' given as target is not a diff, diffsi or elliptic device\n",name);
  for (m=0;m<d->nmodifiers;m++)
    if (d->modifiers[m]==self) EXPECTED_ERROR("device '%s' is given twice as target\n",name);
  d->modifiers=realloc(d->modifiers,(d->nmodifiers+1)*sizeof(Device *));
  if (!d->modifiers) ABORT("could not add a modifier to device '%s'\n",name);
  d->modifiers[d->nmodifiers++]=self;
  return 1;
}

CREATE_HEAD(inner_bc)
{
  /* advance= is a generic device parameter, see create() in init.c */
  ACCEPTI(v0,INONE,0,(int)vmax-1);
  ACCEPTR(c0,RNONE,RNONE,RNONE);
  ACCEPTR(c1,RNONE,RNONE,RNONE);
  ASSERT(c1!=c0);
  ACCEPTR(hx,RNONE,RSUCC(0),RNONE);
  ACCEPTRK(Sigma,RNONE,0,RNONE);  /* Sigma=0 is full disconnect; makes sense, too */
  int nnb=0;
  ACCEPTI(manypoint,1,0,1); /* this choice is independent on diffusivity of the bulk? */
  switch (dim) {
  case 1:
    nnb=i1nnb;
    break;
  case 2:
    nnb=(manypoint)?m2nnb:i2nnb;
    break;
  case 3:
    nnb=(manypoint)?m3nnb:i3nnb;
    break;
  }
  S->nnb=nnb;
  /* The weights in layers w0..w1, or else in the target devices */
  ACCEPTI(w0,-1,-1,vmax-1);
  if (w0>=0) {
    ACCEPTI(w1,INONE,w0,vmax-1);  
    if (w1-w0+1!=nnb) {
      MESSAGE("w0=%d w1=%d vmax=%d nnb=%d\n",w0,w1,vmax,nnb);
      ASSERT(w1-w0+1==nnb);
    }
    if (find_key("target=",w)) EXPECTED_ERROR("target is not allowed with w0..w1\n");
    DEVICE_REQUIRES_SYNC;
    DEVICE_ALWAYS_RUNS;
  } else {
    /* A modifier of the weights of the target devices: they apply it wherever they	*/
    /* work, so it has no space of its own, and does nothing by itself.		*/
    char *p, *q;
    if (find_key("w1=",w)) EXPECTED_ERROR("w1 is given but w0 is not\n");
    S->w1=-1;
    if (dev->advance)
      EXPECTED_ERROR("advance=1 needs the weights in layers w0..w1; without them, this device\n"
		     "modifies the weights of its target devices whenever they compute them\n");
    if (spaceParametersExist(w))
      EXPECTED_ERROR("without w0..w1, this device applies wherever its target devices work,\n"
		     "so it cannot have space parameters of its own\n");
    if (!find_key("target=",w))
      EXPECTED_ERROR("either w0..w1, or target=name of the device(s) to modify, is needed\n");
    ACCEPTS(target,NULL);
    /* The comma-separated list of target names */
    S->ntargets=0;
    for (p=S->target;*p;p=q) {
      Name name;
      size_t len;
      q=strchr(p,',');
      if (!q) q=p+strlen(p);
      len=q-p;
      if (*q) q++;
      if (len==0) EXPECTED_ERROR("empty name in target=%s\n",S->target);
      if (len>=sizeof(Name)) EXPECTED_ERROR("too long name in target=%s\n",S->target);
      memcpy(name,p,len);
      name[len]='\0';
      if (!register_target(dev,name)) return 0;
      S->ntargets++;
    }
    /* All targets must see the same Sigma, or the links between them would not be symmetric */
    /* NB Sigma=~var follows the k-variable var by Sigmaptr, without Sigmaexe */
    if (S->ntargets>1 && (S->Sigmaexe || S->Sigmaptr!=&(S->Sigma)))
      EXPECTED_ERROR("with more than one target, Sigma must be constant\n");
  }
  ACCEPTI(check_positivity,1,0,1);	/* report points with positive central weight */
  ACCEPTI(enforce_positivity,0,0,1);	/* zero their negative links */
  if (dim==3 && (S->check_positivity || S->enforce_positivity))
    EXPECTED_ERROR("check_positivity and enforce_positivity are not implemented in 3D");
}
CREATE_TAIL(inner_bc,1)

/****************/
/* The interface for the devices that compute the weights, see inner_bc.h */

int inner_bc_apply_all(Device *client, Space *s, int nnb, real hx)
{
  ibc_point *pts=NULL;
  unsigned char *claimed=NULL;
  size_t ip, np=s->np;
  int m, check=0, enforce=0;
  char who[sizeof(Name)+32];

  if (client->nmodifiers>UCHAR_MAX)
    EXPECTED_ERROR("device '%s' has more than %d modifiers\n",client->n,UCHAR_MAX);
  if (dim==3)
    EXPECTED_ERROR("inner_bc is not implemented in 3D\n");
  /* All points of the device, whatever the modifiers */
  if (np) {
    CALLOC(pts,np,sizeof(ibc_point));
    CALLOC(claimed,np*(size_t)nnb,sizeof(unsigned char));
  }
  for (ip=0;ip<np;ip++) {
    devicePoint *P=s->p+ip;
    pts[ip].x=P->x;
    pts[ip].y=P->y;
    pts[ip].z=P->z;
    pts[ip].X=(real *)(P->X);
  }
  /* The modifiers in the order of their creation */
  for (m=0;m<client->nmodifiers;m++) {
    Device *d=client->modifiers[m];
    STR *S=(STR *)(d->par);
    if (d->p!=(Proc *)run_inner_bc)
      EXPECTED_ERROR("modifier '%s' of device '%s' is not an inner_bc device\n",d->n,client->n);
    if (S->nnb!=nnb)
      EXPECTED_ERROR("inner_bc '%s' is for a %d-point stencil, but device '%s' has %d points;\n"
		     "set manypoint=%d in inner_bc '%s'\n",d->n,S->nnb,client->n,nnb,(nnb==m2nnb)?1:0,d->n);
    if (!S->hx_warned && fabs(S->hx-hx)>1e-6*fabs(hx)) {
      MESSAGE("\n/* WARNING: hx=%g of inner_bc '%s' differs from hx=%g of device '%s' */\n",
	      S->hx,d->n,hx,client->n);
      S->hx_warned=1;
    }
    if (!ibc_adjust(S,pts,np,claimed,m+1,client)) return 0;
    check|=S->check_positivity;
    enforce|=S->enforce_positivity;
  }
  /* The positivity once, after all modifications */
  snprintf(who,sizeof(who)," for device '%s'",client->n);
  if (check || enforce)
    if (!ibc_positivity(pts,np,-1,(nnb==m2nnb),check,enforce,who)) return 0;
  FREE(claimed);
  FREE(pts);
  return 1;
}
