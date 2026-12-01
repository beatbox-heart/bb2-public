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

/*
 * Common handling of the geometry of top-level X11 windows opened by devices.
 *
 * Script parameters, uniform across all X11 drawing devices:
 *   winx, winy     requested position of the window's top-left corner, in pixels.
 *                  Taken modulo the free space on the screen (screen size minus
 *                  window size), so negative values count from the right/bottom
 *                  edge: winx=-1 is "next to the right edge".
 *   width, height  window size, in pixels.
 *   wmplace        0: put the window at (winx,winy) (USPosition hint is set);
 *                  1: let the window manager choose the position; winx, winy
 *                     are then ignored.
 *
 * Typical use in a device:
 *
 *   typedef struct { ...; X11WIN_FIELDS; ... } STR;
 *   ...
 *   CREATE_HEAD(dev) {
 *     ...
 *     ACCEPT_X11_WINDOW(-1,+1,512,512);   (defines local winx,winy,width,height,wmplace)
 *     ...open display...
 *     x11win_place(theDisplay,theScreen,&winx,&winy,width,height,wmplace);
 *     theWindow=XCreateWindow(...,winx,winy,width,height,...);
 *     theSizeHints.flags=PSize|...;
 *     x11win_hints(&theSizeHints,winx,winy,wmplace);
 *     XSetWMProperties(...,&theSizeHints,...);
 *     XMapWindow(...); ...wait for MapNotify...
 *     if (wmplace) x11win_where(theDisplay,theWindow,&(S->winx),&(S->winy));  (only if needed later)
 *
 * The parameter-related part of this file does not depend on X11;
 * the helper functions are only compiled if X11 is available.
 */

#ifndef _X11WIN_
#define _X11WIN_

/* Fields to be included in the device's STR.
   The names must match the script parameter names, for ACCEPTI. */
#define X11WIN_FIELDS int winx, winy, width, height, wmplace

/* Accept the window geometry parameters from the script string w.
   Like ACCEPTI, defines eponymous local variables winx, winy, width, height, wmplace.
   dfltx, dflty, dfltw, dflth are device-specific defaults. */
#define ACCEPT_X11_WINDOW(dfltx,dflty,dfltw,dflth)				\
  ACCEPTI(wmplace,0,0,1);						\
  if (wmplace && (find_key("winx=",w) || find_key("winy=",w)))		\
    MESSAGE("/* wmplace=1 so given winx/winy will be ignored: window manager will place the window */\n"); \
  ACCEPTI(winx,dfltx,INONE,INONE);					\
  ACCEPTI(winy,dflty,INONE,INONE);					\
  ACCEPTI(width,dfltw,1,INONE);						\
  ACCEPTI(height,dflth,1,INONE)

#if !defined(NOX11)
#include <X11/Xlib.h>
#include <X11/Xutil.h>

/* Wrap one coordinate into [0,space), if there is space at all.
   This allows negative positions to be counted from the right/bottom edge. */
static inline void x11win_wrap (int *pos, int space)
{
  if (space>0) {
    *pos %= space;
    if (*pos<0) *pos += space;
  }
}

/* Compute the actual position to request in XCreateWindow.
   With wmplace, the position is irrelevant as the WM will choose it. */
static inline void x11win_place (Display *dpy, int scr,
				 int *winx, int *winy, int width, int height,
				 int wmplace)
{
  if (wmplace) {
    *winx=*winy=0;
    return;
  }
  x11win_wrap(winx,DisplayWidth (dpy,scr)-width);
  x11win_wrap(winy,DisplayHeight(dpy,scr)-height);
}

/* Add the position hints to the WM_NORMAL_HINTS. Must be called after the
   device has set hints->flags to whatever else it needs (PSize, PAspect etc.).
   Without USPosition/PPosition, the window manager decides the position. */
static inline void x11win_hints (XSizeHints *hints, int winx, int winy, int wmplace)
{
  if (wmplace) {
    hints->flags &= ~(USPosition|PPosition);
  } else {
    hints->flags |= USPosition;
    hints->x = winx;	/* obsolete fields, but some WMs still look at them */
    hints->y = winy;
  }
}

/* Find where the window actually is, after it has been mapped: the
   position of the top-left corner of its top-level ancestor (WM frame
   if the WM reparents, otherwise the window itself), in root
   coordinates. This is consistent with what XMoveWindow() with the
   default NorthWest gravity expects. On failure, *winx,*winy are left
   unchanged. */
static inline void x11win_where (Display *dpy, Window win, int *winx, int *winy)
{
  Window root, parent, *children, top=win, r;
  unsigned int nchildren, ww, hh, bw, depth;
  int x, y;
  for (;;) {
    if (!XQueryTree(dpy,top,&root,&parent,&children,&nchildren)) return;
    if (children) XFree(children);
    if (parent==root || parent==None) break;
    top=parent;
  }
  if (XGetGeometry(dpy,top,&r,&x,&y,&ww,&hh,&bw,&depth)) {
    *winx=x;
    *winy=y;
  }
}

#endif /* !NOX11 */

#endif /* _X11WIN_ */
