#!/usr/bin/python3

import qplot as qp
import numpy as np

pdx = .4
pdy = .55
sdy = .23
overlap = .1
VV = .75
SS = .25
DV = .3

def drawslice(x0, y0, s, C, R, s0=0,
              label=True, overlap=overlap, edge=True, sdy=sdy):
    ys = -sdy*s
    if edge:
        qp.pen('k', .5)
    else:
        qp.pen('none')
    qp.brush('w', .9)
    x1 = x0 + C - (C-1)*overlap
    y1 = y0 + R - (R-1)*overlap
    qp.fill([x0+pdx*y0, x1+pdx*y0, x1+pdx*y1, x0+pdx*y1],
            [ys+pdy*y0, ys+pdy*y0, ys+pdy*y1, ys+pdy*y1])

    if label:
        if type(label)==bool:
            label = f"{s-s0}"
        qp.pen('k', .5)
        qp.at(x0 + pdx*y0, ys + pdy*y0)
        qp.align('right', 'bottom')
        qp.text(f'slice {label}~', dx=-2, dy=-2)


def drawsubtile(x0, y0, s, ix, iy, N=5, M=5, margin=.15, raiseds=0,
                c=0, C=3, r=0, R=2, overlap=overlap, sdy=sdy):
    ys = -sdy*s
    xa = x0 + (ix + margin)/N + c * (1-overlap)
    ya = y0 + (iy + margin)/M + r * (1-overlap)
    x1 = xa + (1 - 2*margin)/N
    y1 = ya + (1 - 2*margin)/M
    xx = [xa+pdx*ya, x1+pdx*ya, x1+pdx*y1, xa+pdx*y1]
    yy = [ys+pdy*ya, ys+pdy*ya, ys+pdy*y1, ys+pdy*y1]
    nxx = [xx[(k+1)%4] for k in range(4)]
    nyy = [yy[(k+1)%4] for k in range(4)]
    qp.fill(xx, yy)
             
    if raiseds != 0:
        qp.pen(alpha=.15)
        for x, y, nx, ny in zip(xx, yy, nxx, nyy):
            qp.fill([x, nx, nx, x], [y, ny, ny+sdy*raiseds, y+sdy*raiseds])
            #qp.plot([x, x], [y, y+sdy*raiseds])
        
def drawtile(x0, y0, s, c, r, C, R, S, s0=0,
             label=False, overlap=overlap, sdy=sdy):
    ys = -sdy*s
    qp.pen('k', .5, alpha=.15)
    a = (c - (C-1)/2) / ((C-1)/2+1e-9)
    b = (r - (R-1)/2) / ((R-1)/2+1e-9)
    phi  = np.arctan2(b,a)-1.1*np.pi
    VV1 = VV - DV*(s-s0)/S
    RGB = [VV1+SS*np.cos(phi),
           VV1+SS*np.cos(phi-2*np.pi/3),
           VV1+SS*np.cos(phi+2*np.pi/3)]
    qp.brush(RGB, alpha=.4)
    xa = x0 + c * (1-overlap)
    ya = y0 + r * (1-overlap)
    x1 = xa + 1
    y1 = ya + 1
    qp.fill([xa+pdx*ya, x1+pdx*ya, x1+pdx*y1, xa+pdx*y1],
             [ys+pdy*ya, ys+pdy*ya, ys+pdy*y1, ys+pdy*y1])

    if label:
        qp.pen('k', .5)
        qp.at(xa+.5 + pdx*(ya+.5), ys +.1*sdy + pdy*(ya+.5))
        qp.align('center', 'middle')
        qp.text(f'montage', dy=-5, dx=3.5)
        qp.text(f'{R-1-r}{c}', dy=5, dx=-3.5)

        
#%%
def drawrun(s0, x0, y0, C, R, S,
            tilelabels=True, fig=True, sdy=sdy):
    if fig:
        qp.figure('s1', 4, 2.2)        
    for s in range(s0+S-1, s0-1, -1):
        drawslice(x0, y0, s, C, R, s0, label=tilelabels, sdy=sdy)
    
        for c in range(C):
            for r in range(R-1,-1,-1):
                drawtile(x0, y0, s, c, r, C, R, S, s0, sdy=sdy,
                         label=tilelabels and s==s0)

    qp.shrink(1, 1)

#%%

def drawmontage(C, R):
    qp.figure('s2', 2.5, 1.5)
    ds = 1.
    S = ds
    for s, lbl in zip([ds, 0], [1,0]):
        drawslice(1, 1, s, 1, 1, label=f"{lbl}", edge=False)
        drawtile(overlap, overlap, s, 1, 1, C, R, S)
        qp.brush(alpha=.1)#'none')
        for ix in range(5):
            for iy in range(5):
                r = ds if s==ds and (True or iy==0 or ix==4) else 0
                qp.pen('k', .25)
                drawsubtile(1, 1, s, ix, iy, raiseds=r)
    qp.shrink(1, 1)
#%%

def drawlateral(C, R):
    qp.figure('s3', 3, 1.)
    for c in range(2):
        ix = 0 if c else 9
        s = .1 if c==0 else 0
        r = s
        drawtile(0, 0, s, c, 1, C, R, 1, label=True)#, overlap=-.2)
        for iy in range(5):
            drawsubtile(0, 0, s, ix, iy, raiseds=r, N=10, c=c, r=1, C=C)#, overlap=-.2)
    qp.shrink(1, 1)
#%%

def drawlateral2(C, R):
    qp.figure('s4', 3, 2.2)
    for c in [0,1]: # actually row
        ix = 0 if c else 9 # actually iy
        s = .1 if c==0 else 0
        r = s
        drawtile(0, 0, s, 0, c, C, R, 1, label=True)#, overlap=-.2)
        for iy in range(5):
            drawsubtile(0, 0, s, iy, ix, raiseds=r, M=10, r=c, R=R)#, overlap=-.2)
    qp.shrink(1, 1)

#%%
def drawmontage2(C, R):
    qp.figure('s5', 2, 1.5)
    ds = 1.
    S = ds
    for s, lbl in zip([ds, 0], [1,0]):
        drawslice(0, 0, s, 1, 1, label=f"{lbl}", edge=False)
        drawtile(0, 0, s, 0, 0, C, R, S)
        qp.brush(alpha=.1)#'none')
        for iy in range(5):
            #for iy in range(5):
            ix = 9
            r = ds if s==ds and (True or iy==0 or ix==4) else 0
            qp.pen('k', .25)
            drawsubtile(0, 0, s, ix, iy, raiseds=r, N=10)
    qp.shrink(1, 1)

#%%
def drawruns():
    qp.figure('s6', 3, 2.2)
    sdy = .05
    drawrun(0, 0, 0, 3, 2, 20, tilelabels=False, fig=False, sdy=sdy)
    drawrun(-10, .5, .5, 2, 1, 10, tilelabels=False, fig=False, sdy=sdy)
    qp.pen('k')
    #qp.at(1.3*pdx, 20*sdy)
    #qp.align('right', 'middle')
    #qp.text('run 1', dx=-1, dy=3)
    #qp.at(2.2*pdx, 20*sdy+.5*pdy)
    #qp.text('run 0', dx=-1, dy=3)

    qp.align('center', 'middle')
    qp.at(1.5, -1.5*pdy + 20*sdy)
    qp.text('run 1')
    qp.at(1.75, -1*pdy + 30*sdy)
    qp.text('run 0')
    
    qp.shrink(1,1)
#%%
        
drawrun(0, 0, 0, 3, 2, 5)
qp.save("geometry-run.pdf")
drawmontage(3, 2)
qp.save("geometry-montage.pdf")
drawlateral(3, 2)
qp.save("geometry-slice1.pdf")
drawlateral2(3, 2)
qp.save("geometry-slice2.pdf")
drawmontage2(3, 2)
qp.save("geometry-montage2.pdf")
drawruns()
qp.save("geometry-runs.pdf")
