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

/* inner_bc.h: the interface of the inner_bc device for the devices that
 * compute the diff weights (diff, diffsi, elliptic, see diffweights_code.h),
 * which inner_bc devices without w0..w1 register themselves as modifiers of,
 * by their parameter target=. Include after device.h. */

#ifndef INNER_BC_H
#define INNER_BC_H

/* Apply the modifiers client->modifiers[] of the caller device client, all of	*/
/* which must be inner_bc devices, in the order of their creation, to its weights	*/
/* P->X at all points P of its space s, then check or enforce the positivity of	*/
/* the central weights, if any of them asks for it. nnb and hx are the stencil	*/
/* size and the space step of the caller device. Collective in MPI: to be called	*/
/* by all processes, as the weights are computed. Returns 1 on success.		*/
int inner_bc_apply_all(Device *client, Space *s, int nnb, real hx);

#endif /* INNER_BC_H */
