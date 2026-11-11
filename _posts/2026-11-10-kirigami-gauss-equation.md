---
layout: post
title: "From flat tiles to a curved sheet: the Gauss equation of kirigami"
date: 2026-11-10 10:00:00 +0800
description: "A self-contained, undergraduate-level derivation of the equation that fixes the Gaussian curvature of a deployed kirigami sheet from its compact pattern and its openings."
tags: [kirigami, differential geometry, Gauss equation, tutorial]
categories: [research]
thumbnail: assets/img/blog/kirigami-gauss/roadmap.png
toc:
  sidebar: left
  collapse: auto
---

<!-- In Markdown paragraphs and tables, inline math uses $$...$$ rather than $...$ because kramdown's GFM parser treats underscores inside $...$ as emphasis. Kramdown converts inline $$...$$ to \(...\), which MathJax renders inline; display equations use $$...$$ on their own lines. Inside raw HTML blocks such as the captions, $...$ is left untouched and is safe. -->

Take a sheet of paper, cut the familiar pattern of rotating squares, and pull. The tiles are flat and do not stretch. Yet the deployed sheet can be a bowl, a saddle, or a curved cap. Where does the curvature come from?

The surprising answer is that it was already in the pattern. Gauss's _Theorema Egregium_ says that the Gaussian curvature $$K$$ of a surface is fixed by its metric, that is, by lengths and angles alone. (Recall that $$K$$ is the product of the two principal curvatures; equivalently, it is the angle defect per unit area in the limit of a small loop.) For a kirigami sheet, the metric of each block is fixed by the shape of that block in the compact state and by how far it has opened. So $$K$$ is determined by the compact lattice and by the field of openings, without any need to know how the sheet sits in three-dimensional space.

The purpose of this post is to decode that statement into a formula. We will derive, from scratch,

$$
\begin{gathered}
K\det\Phi=\operatorname{curl}\boldsymbol{\omega},
\qquad
\boldsymbol{\omega}=-\frac{\Phi^{\mathsf T}\mathbf{q}}{\det\Phi},\\
\mathbf{q}=\sin\phi\,J\Delta X+\partial_\phi\Phi\,J\nabla\phi .
\end{gathered}
$$

Every symbol will be defined below. The only prerequisites are multivariable calculus (partial derivatives and line integrals) and linear algebra (matrices and determinants). The differential geometry we need — 1-forms, the exterior derivative, the connection, and curvature — will be built as we go. The route is summarised in the figure.

The first six sections build the language, section 7 applies it to the kirigami lattice, and section 8 checks the result against a numerical experiment. If you want the destination first, read the formula above and the dictionary at the end; the middle is the derivation.

![The logical route from a compact kirigami lattice to the Gauss equation.]({{ '/assets/img/blog/kirigami-gauss/roadmap.png' | relative_url }})

<div class="caption">
The whole derivation on one page. The compact lattice and the opening field determine a coframe; the coframe has a closure defect (torsion); closing the deployed sheet forces the frame to turn (the connection); and the turning that cannot be undone around a loop is the curvature. The torsion splits into a tile part and an opening part.
</div>

This post is an expanded version of the supplementary primer for our paper with Gary P. T. Choi, [_A unified geometric design framework for kirigami structures_](https://arxiv.org/abs/2608.30032). The derivation itself is classical differential geometry; the split of the curvature into a tile part and an opening part is what is special to the kirigami setting.

## 1. The data: a lattice of blocks

A kirigami pattern of the rotating-squares type is an array of rigid tiles connected at corners. It is convenient to group the tiles into $$2\times2$$ blocks. Label the blocks by continuous coordinates $$(s,t)$$, one unit per tile step. Let

$$
X(s,t)\in\mathbb{R}^2
$$

be the centre of the block in the compact, flat state, and let

$$
Y(s,t)\in\mathbb{R}^3
$$

be its centre after deployment. The compact sheet is flat, so the Jacobian $$\nabla X$$ is a $$2\times2$$ matrix; the deployed sheet is curved, so $$\nabla Y$$ is a $$3\times2$$ matrix.

Two more fields describe the mechanism at each block:

- the opening $$\phi(s,t)$$, half the relative rotation of neighbouring tiles;
- the rotation $$\gamma(s,t)$$ of a local frame, a bookkeeping choice that will disappear from the curvature.

Let

$$
J=\begin{pmatrix}0&-1\\ 1&0\end{pmatrix}
$$

be the quarter-turn, and for a $$2\times2$$ matrix $$A$$ let

$$
\operatorname{cof}A=\det(A)A^{-\mathsf T}=JAJ^{\mathsf T}
$$

be its cofactor matrix. In components, if $$A=(a_{ij})$$ with entries $$a_{11}=a$$, $$a_{12}=b$$, $$a_{21}=c$$, $$a_{22}=d$$, then $$\operatorname{cof}A$$ has entries $$d,-c,-b,a$$ in the same order.

The entire geometry of the mechanism is encoded in the **lattice law**

$$
\nabla Y=[\mathbf{t}_1\ \mathbf{t}_2]\,R(\gamma)\,\Phi,
\qquad
\Phi=\cos\phi\,\nabla X+\sin\phi\,\operatorname{cof}\nabla X .
$$

Here $$\mathbf{t}_1,\mathbf{t}_2$$ are any orthonormal basis of the tangent plane of the deployed sheet (so $$[\mathbf{t}_1\ \mathbf{t}_2]$$ is the $$3\times2$$ matrix with those columns), and $$R(\gamma)$$ is the rotation by $$\gamma$$ in that plane. The matrix $$\Phi$$ is the important object. It blends the compact lattice with its quarter-turned copy: at $$\phi=0$$ it is $$\nabla X$$, and at $$\phi=\pi/2$$ it is $$\operatorname{cof}\nabla X$$, the second compact state of the mechanism. For a uniform pattern the law is exact; for an optimised pattern it holds up to second differences of the tile shapes. This is the only approximation in the geometric derivation itself; the numerical derivatives add a discretisation error, discussed at the end.

We take this law as the starting point. It is the kinematic statement that a block is a parallelogram whose shape is set by the compact lattice and the opening; its derivation from the tile geometry is in the SI. Everything that follows is the differential geometry that turns this law into curvature.

A simple check is a uniform square lattice, $$\nabla X=a I$$. Then $$\operatorname{cof}\nabla X=a I$$ and

$$
\Phi=a(\cos\phi+\sin\phi)I .
$$

The deployed sheet is just a uniformly scaled plane at every opening, so it must stay flat. We will recover this fact from the curvature formula at the end.

## 2. The coframe: reading the deployed step

A small step $$(ds,dt)$$ in the index plane moves the deployed point by

$$
dY=\partial_sY\,ds+\partial_tY\,dt=\nabla Y\begin{pmatrix}ds\\ dt\end{pmatrix}.
$$

Insert the lattice law and write

$$
[\mathbf{E}_1\ \mathbf{E}_2]=[\mathbf{t}_1\ \mathbf{t}_2]\,R(\gamma)
$$

for the rotated frame. Then

$$
dY=[\mathbf{E}_1\ \mathbf{E}_2]\,\Phi\begin{pmatrix}ds\\ dt\end{pmatrix}
=\mathbf{E}_1\,\theta^1+\mathbf{E}_2\,\theta^2,
$$

where

$$
\theta^1=\Phi_{11}\,ds+\Phi_{12}\,dt,
\qquad
\theta^2=\Phi_{21}\,ds+\Phi_{22}\,dt .
$$

The two 1-forms $$\theta^1,\theta^2$$ are called the **coframe**. They are simply the two rows of $$\Phi$$, read as 1-forms. Their meaning is direct: for a step $$(ds,dt)$$, $$\theta^1$$ and $$\theta^2$$ are the components of the deployed step in the frame $$\mathbf{E}_1,\mathbf{E}_2$$.

![A unit index square and the deployed block it becomes.]({{ '/assets/img/blog/kirigami-gauss/coframe.png' | relative_url }})

<div class="caption">
Left: a unit square in the index plane. Right: the deployed block in the tangent plane. The components of $\partial_sY$ in the frame $\mathbf{E}_1,\mathbf{E}_2$ are the first column of $\Phi$, and those of $\partial_tY$ are the second column. Reading $\Phi$ by rows instead gives the 1-forms $\theta^1,\theta^2$, which measure an arbitrary step. The frame is turned by $\gamma$ from a reference frame $\mathbf{t}_1,\mathbf{t}_2$; that turn will drop out of the curvature.
</div>

Because $$\mathbf{E}_1,\mathbf{E}_2$$ are orthonormal,

$$
|dY|^2=(\theta^1)^2+(\theta^2)^2 .
$$

In matrix form the metric is

$$
g=\nabla Y^{\mathsf T}\nabla Y=\Phi^{\mathsf T}\Phi,
$$

and the area element is

$$
dA=\theta^1\wedge\theta^2=\det\Phi\,ds\,dt .
$$

So $$\det\Phi$$ is the area of the deployed block per unit area of the index plane. Notice that $$\gamma$$ has disappeared: rotating the frame rotates the two components into each other, but does not change lengths or areas.

## 3. The toolbox: 1-forms, the exterior derivative, and Stokes

A **1-form** on the index plane is a field that eats a small step and returns a number linearly:

$$
\alpha=a\,ds+b\,dt,
\qquad
\alpha(\delta s,\delta t)=a\,\delta s+b\,\delta t .
$$

Any pair of functions $$(a,b)$$ is a 1-form. In the discrete picture, a 1-form is simply a number on every edge between neighbouring blocks.

The **exterior derivative** $$d\alpha$$ measures the failure of $$\alpha$$ to be a gradient. Go once around a small counter-clockwise square of side $$\varepsilon$$. The bottom and top edges contribute

$$
\varepsilon\big[a(s,t)-a(s,t+\varepsilon)\big]\approx-\varepsilon^2\partial_t a,
$$

and the right and left edges contribute $$\varepsilon^2\partial_s b$$. Hence

$$
\oint_{\partial\square}\alpha\approx(\partial_s b-\partial_t a)\,\varepsilon^2,
\qquad
d\alpha:=(\partial_s b-\partial_t a)\,ds\wedge dt .
$$

We write

$$
\operatorname{curl}\alpha=\partial_s b-\partial_t a
$$

for the scalar coefficient, so that $$d\alpha=(\operatorname{curl}\alpha)\,ds\wedge dt$$.

![Circulation of a 1-form around a small square and Stokes' theorem.]({{ '/assets/img/blog/kirigami-gauss/stokes.png' | relative_url }})

<div class="caption">
Left: going around a small square of the index plane, the four edge contributions add up to the curl times the area. This is the definition of $d\alpha$. Right: adding squares makes the interior edges cancel, which gives Stokes' theorem.
</div>

Adding squares gives **Stokes' theorem** (Green's theorem in the plane):

$$
\oint_{\partial D}\alpha=\iint_D d\alpha=\iint_D\operatorname{curl}\alpha\,ds\,dt .
$$

The **wedge product** of two 1-forms is

$$
\alpha\wedge\beta=(a_1b_2-a_2b_1)\,ds\wedge dt,
$$

the signed area of the parallelogram spanned by $$(a_1,a_2)$$ and $$(b_1,b_2)$$ in the $$(\alpha,\beta)$$ coordinates. In particular, if $$\theta^1,\theta^2$$ are the rows of $$\Phi$$, then

$$
\theta^1\wedge\theta^2=\det\Phi\,ds\wedge dt .
$$

Three rules will be used repeatedly:

$$
d(df)=0,
\qquad
d(f\alpha)=df\wedge\alpha+f\,d\alpha,
$$

and, for a vector-valued function $$\mathbf{E}$$ and a 1-form $$\alpha$$,

$$
d(\mathbf{E}\,\alpha)=d\mathbf{E}\wedge\alpha+\mathbf{E}\,d\alpha .
$$

The first rule says that the curl of a gradient vanishes, which is the statement that $$d^2=0$$.

## 4. The connection: how fast the frame turns

Move along the surface, and the frame $$\mathbf{E}_1,\mathbf{E}_2$$ turns. Its tangential turning is a 1-form $$\boldsymbol{\omega}$$, defined by

$$
d\mathbf{E}_1=-\boldsymbol{\omega}\,\mathbf{E}_2+\beta_1\mathbf{N},
\qquad
d\mathbf{E}_2=\boldsymbol{\omega}\,\mathbf{E}_1+\beta_2\mathbf{N},
$$

where $$\mathbf{N}$$ is the unit normal. Orthonormality forces the $$\mathbf{E}_1$$-part of $$d\mathbf{E}_1$$ to vanish and the two tangential coefficients to be opposite; the sign is a convention. The normal parts $$\beta_1,\beta_2$$ describe how the surface bends in space. They will appear once, when we compute the curvature.

In components, $$\boldsymbol{\omega}=\omega_s\,ds+\omega_t\,dt$$ with

$$
\omega_s=-\mathbf{E}_2\cdot\partial_s\mathbf{E}_1,
\qquad
\omega_t=-\mathbf{E}_2\cdot\partial_t\mathbf{E}_1 .
$$

We will pass freely between the 1-form $$\omega_s\,ds+\omega_t\,dt$$ and its component column $$(\omega_s,\omega_t)$$; the context makes clear which is meant.

What does $$\boldsymbol{\omega}$$ mean? Let

$$
\mathbf{V}=\cos\psi\,\mathbf{E}_1+\sin\psi\,\mathbf{E}_2
$$

be a unit tangent vector that is **parallel**, meaning that its tangential derivative is zero. Using the definition of $$\boldsymbol{\omega}$$,

$$
d\mathbf{V}=(d\psi-\boldsymbol{\omega})(-\sin\psi\,\mathbf{E}_1+\cos\psi\,\mathbf{E}_2)+(\cdots)\mathbf{N}.
$$

So $$\mathbf{V}$$ is parallel exactly when

$$
d\psi=\boldsymbol{\omega}.
$$

In words: $$\boldsymbol{\omega}$$ is the rate at which a parallel vector turns _as seen from the frame_. Equivalently, it is minus the rate at which the frame turns against parallel transport.

### A flat example: polar coordinates

Take the plane in polar coordinates,

$$
Y=(r\cos\alpha,r\sin\alpha),
\qquad
\mathbf{E}_1=\mathbf{e}_r,
\qquad
\mathbf{E}_2=\mathbf{e}_\alpha .
$$

Then

$$
\theta^1=dr,
\qquad
\theta^2=r\,d\alpha,
\qquad
\boldsymbol{\omega}=-d\alpha .
$$

The frame does turn: walking around a circle, $$\mathbf{e}_r$$ rotates. But $$\boldsymbol{\omega}=-d\alpha$$ is a gradient (away from the origin, where the polar frame is undefined), so

$$
d\boldsymbol{\omega}=-d(d\alpha)=0.
$$

A constant vector in the plane makes the angle $$\psi=-\alpha$$ with $$\mathbf{e}_r$$, so $$d\psi=-d\alpha=\boldsymbol{\omega}$$, as required. The nonzero connection is pure bookkeeping: it can be removed by choosing a non-rotating frame. **A turning frame does not by itself mean curvature.** Only turning that cannot be undone around a loop does.

### A curved example: the sphere

Now take the unit sphere with latitude $$s$$ and longitude $$t$$:

$$
Y=(\cos s\cos t,\ \cos s\sin t,\ \sin s).
$$

Let $$\mathbf{E}_1=\partial_sY$$ point north, let $$\mathbf{E}_2=\partial_tY/\cos s$$ point east, and let $$\mathbf{N}=\mathbf{E}_1\times\mathbf{E}_2=-Y$$. Differentiating,

$$
\partial_s\mathbf{E}_1=\mathbf{N},
\qquad
\partial_t\mathbf{E}_1=-\sin s\,\mathbf{E}_2,
$$

so

$$
d\mathbf{E}_1=-\sin s\,dt\,\mathbf{E}_2+ds\,\mathbf{N},
\qquad
\boldsymbol{\omega}=\sin s\,dt,
\qquad
\beta_1=ds .
$$

Walking north, the north direction changes only by tipping into the sphere, so $$\omega_s=0$$. Walking east, it tips towards $$-\mathbf{E}_2$$ (west), because the meridians converge at the pole. This time

$$
d\boldsymbol{\omega}=\cos s\,ds\wedge dt,
$$

which is not zero. The sphere is curved. In the next two sections we will see that this $$d\boldsymbol{\omega}$$, divided by the area element $$\theta^1\wedge\theta^2$$, is exactly the Gaussian curvature.

## 5. Cartan I: the coframe must close, and the frame pays the defect

The coframe $$\theta^1,\theta^2$$ is read from $$\Phi$$, while the connection $$\boldsymbol{\omega}$$ was defined by how the frame turns in space. Cartan's first structure equation says that the coframe alone determines $$\boldsymbol{\omega}$$.

Because $$Y$$ is a function, $$d(dY)=0$$. Apply $$d$$ to $$dY=\mathbf{E}_1\theta^1+\mathbf{E}_2\theta^2$$ and use the definition of $$\boldsymbol{\omega}$$:

$$
\begin{aligned}
0&=d\mathbf{E}_1\wedge\theta^1+\mathbf{E}_1\,d\theta^1
   +d\mathbf{E}_2\wedge\theta^2+\mathbf{E}_2\,d\theta^2\\
&=\mathbf{E}_1\big(d\theta^1+\boldsymbol{\omega}\wedge\theta^2\big)
 +\mathbf{E}_2\big(d\theta^2-\boldsymbol{\omega}\wedge\theta^1\big)
 +(\cdots)\mathbf{N}.
\end{aligned}
$$

The tangential components give **Cartan's first structure equations**:

$$
d\theta^1=-\boldsymbol{\omega}\wedge\theta^2,
\qquad
d\theta^2=\boldsymbol{\omega}\wedge\theta^1 .
$$

The left-hand sides are the **torsion** of the coframe. Write

$$
d\theta^a=q_a\,ds\wedge dt,
\qquad
q_a=\operatorname{curl}(\text{row }a)=\partial_s\Phi_{a2}-\partial_t\Phi_{a1}.
$$

The rows of $$\Phi$$ are generally not gradients, so $$\mathbf{q}=(q_1,q_2)^{\mathsf T}$$ is generally nonzero. The turning of the frame on the right is exactly what accounts for it.

### Solving for the connection

Cartan I is linear in $$\boldsymbol{\omega}=\omega_s\,ds+\omega_t\,dt$$. With $$\theta^a=\Phi_{a1}ds+\Phi_{a2}dt$$, the wedge rule gives

$$
q_1=-(\omega_s\Phi_{22}-\omega_t\Phi_{21}),
\qquad
q_2=\omega_s\Phi_{12}-\omega_t\Phi_{11},
$$

that is,

$$
\mathbf{q}=-\operatorname{cof}\Phi\;\boldsymbol{\omega}.
$$

Since $$(\operatorname{cof}\Phi)^{-1}=\Phi^{\mathsf T}/\det\Phi$$,

$$
\boldsymbol{\omega}=-\frac{\Phi^{\mathsf T}\mathbf{q}}{\det\Phi}.
$$

This is the middle formula displayed at the top. It says that the torsion determines the connection completely. This is the **Levi-Civita connection**: it depends only on the metric, not on how the sheet is embedded in space.

### A numerical check on the sphere

![The torsion gap on the sphere.]({{ '/assets/img/blog/kirigami-gauss/sphere-closure.png' | relative_url }})

<div class="caption">
(a) A coordinate rectangle on the sphere, with the north-east frame at the middle of each leg. (b) The four legs drawn as if the frame were the same everywhere. The loop fails to close by $\oint\theta^2=-0.155$, because the top parallel is shorter than the bottom one. (c) The same legs drawn in their own frames, rotated by the accumulated turning $\chi=\int\boldsymbol{\omega}$. The loop now closes to within $0.020$, a third-order remainder. A parallel-transported vector returns turned by $\oint\boldsymbol{\omega}=+0.090$, which is the curvature of the patch.
</div>

Take the frame above on the rectangle

$$
s\in[\pi/3-0.15,\ \pi/3+0.15],
\qquad
t\in[0,0.6].
$$

Walk the loop counter-clockwise in $$(s,t)$$: north, east, south, west. The four legs have

$$
\oint\theta^2=b(\cos s_1-\cos s_0)=-0.155
$$

if the frame is treated as fixed. The loop does not close. But the frame turns by

$$
\oint\boldsymbol{\omega}=b(\sin s_1-\sin s_0)=+0.090,
$$

and this turning accounts for the gap. The remaining $$0.020$$ is what is left because a curved loop cannot be drawn flat exactly; it shrinks like the cube of the loop size, while the gap and the turning shrink like the area. For small loops, Cartan I is exact. A parallel-transported vector also comes back rotated by $$+0.090$$ relative to the frame, rather than by $$0$$. That leftover rotation is the curvature, and it is the subject of the next section.

## 6. Cartan II: curvature is the turning that does not integrate out

Now apply $$d$$ to the definition of $$d\mathbf{E}_1$$. Since $$d(d\mathbf{E}_1)=0$$, and with

$$
d\mathbf{N}=-\beta_1\mathbf{E}_1-\beta_2\mathbf{E}_2
$$

(which follows from $$\langle d\mathbf{N},\mathbf{E}_a\rangle=-\langle\mathbf{N},d\mathbf{E}_a\rangle$$),

$$
0=d(d\mathbf{E}_1)
=-d\boldsymbol{\omega}\,\mathbf{E}_2+\boldsymbol{\omega}\wedge d\mathbf{E}_2
+d\beta_1\,\mathbf{N}-\beta_1\wedge d\mathbf{N}.
$$

The $$\mathbf{E}_2$$-component reads

$$
0=-d\boldsymbol{\omega}+\beta_1\wedge\beta_2,
$$

so

$$
d\boldsymbol{\omega}=\beta_1\wedge\beta_2 .
$$

It remains to identify $$\beta_1\wedge\beta_2$$ with the curvature.

### The shape operator

Because $$\lvert\mathbf{N}\rvert=1$$, the normal cannot grow; it can only tip. So its change $$d\mathbf{N}(\delta)$$ over a step $$\delta$$ is a tangent vector. Every tangent vector is $$dY$$ of some step, so $$d\mathbf{N}(\delta)$$ is the image of another step on the index plane. Call that step $$S\delta$$:

$$
d\mathbf{N}(\delta)=dY(S\delta).
$$

The linear map $$S$$, from steps to steps, is the **shape operator**. It turns "where I walk" into "where the normal goes", with the latter measured as a step on the surface. Like a derivative, it changes from point to point.

![The shape operator and holonomy.]({{ '/assets/img/blog/kirigami-gauss/shape-operator.png' | relative_url }})

<div class="caption">
(a) A frame turned by $\alpha=\pi/6$ from the principal axes, with the normal sections along $\mathbf{E}_1$ and $\mathbf{E}_2$. (b) A unit step along $\mathbf{E}_1$ tips the normal by $d\mathbf{N}(e_1)$ (red), whose components are $S_{11}$ (bending along $\mathbf{E}_1$) and $S_{21}$ (twist). (c) The entries of $S$ change with the frame, but $\det S=K$ and $\operatorname{tr}S=2H$ do not. (d) Parallel transport around a spherical triangle turns a vector by $\pi/2$, the area of the triangle.
</div>

### Explore the shape operator in 3D

The model in panels (a)–(c) is available below. It is the graph $$z=-\tfrac12(\kappa_1x^2+\kappa_2y^2)$$ at the origin, with $$\kappa_1=1$$ and $$\kappa_2=-\tfrac12$$, together with the principal axes, the frame $$\mathbf{E}_1,\mathbf{E}_2$$, and the old and new normals. Drag to rotate, scroll or pinch to zoom, and right-drag (two fingers on a touch screen) to pan. The light-blue surface is the graph; the principal axes are grey; $$\mathbf{E}_1$$ is blue and $$\mathbf{E}_2$$ is purple.

<link rel="stylesheet" href="{{ '/assets/css/kirigami-viewer.css' | relative_url }}">

<div class="kirigami-viewer" data-kirigami-viewer
     data-obj="{{ '/assets/models/kirigami/shape_operator_3d.obj' | relative_url }}"
     data-mtl="{{ '/assets/models/kirigami/shape_operator_3d.mtl' | relative_url }}">
  <div class="kirigami-viewer__stage" role="application" aria-label="Interactive 3D model of the shape operator. Drag to rotate, scroll or pinch to zoom, right-drag or two-finger pan.">
    <canvas tabindex="0" aria-label="Interactive 3D canvas. Drag to rotate, scroll or pinch to zoom, right-drag or two-finger pan.">Your browser does not support the canvas element.</canvas>
    <div class="kirigami-viewer__status" aria-live="polite">Loading 3D model…</div>
  </div>
  <div class="kirigami-viewer__bar">
    <span class="kirigami-viewer__hint">Drag to rotate · scroll or pinch to zoom · right-drag or two-finger pan</span>
    <div class="kirigami-viewer__actions">
      <button type="button" data-action="reset">Reset view</button>
      <button type="button" data-action="wireframe" aria-pressed="false">Wireframe</button>
      <button type="button" data-action="spin" aria-pressed="false">Auto-rotate</button>
    </div>
  </div>
  <div class="kirigami-viewer__meta">
    Model: <a href="{{ '/assets/models/kirigami/shape_operator_3d.obj' | relative_url }}" download>OBJ</a>
    · <a href="{{ '/assets/models/kirigami/shape_operator_3d.mtl' | relative_url }}" download>MTL</a>
  </div>
</div>

<noscript><div class="caption">The interactive 3D viewer needs JavaScript. The static figure above shows the same model, and the OBJ and MTL files are linked below the viewer.</div></noscript>

<script type="importmap">{"imports":{"three":"https://cdn.jsdelivr.net/npm/three@0.160.0/build/three.module.js","three/addons/":"https://cdn.jsdelivr.net/npm/three@0.160.0/examples/jsm/"}}</script>
<script type="module" src="{{ '/assets/js/kirigami-viewer.js' | relative_url }}"></script>

<div class="caption">
The same shape-operator model as panels (a)–(c), rendered interactively from the SI's OBJ and MTL files. The toolbar can reset the camera, show the triangulation, or start a slow automatic rotation; dragging stops the rotation and hands control to you.
</div>

Choose the basis of steps $$e_b$$ with $$dY(e_b)=\mathbf{E}_b$$, so that $$\theta^a(e_b)=\delta_{ab}$$. In this basis, the matrix of $$S$$ has entries

$$
S_{ab}=\theta^a(Se_b).
$$

Reading $$d\mathbf{N}(\delta)=dY(S\delta)$$ in the frame gives

$$
\beta_a=-S_{ab}\,\theta^b
\qquad(\text{sum over }b),
$$

or, equivalently,

$$
S_{ab}=-\beta_a(e_b)=\mathbf{E}_a\cdot d\mathbf{N}(e_b).
$$

So $$S_{11}$$ is the normal curvature along $$\mathbf{E}_1$$, $$S_{22}$$ is the normal curvature along $$\mathbf{E}_2$$, and $$S_{21}$$ measures how much the normal tips sideways while one walks along $$\mathbf{E}_1$$ — the twist. The eigenvalues of $$S$$ are the principal curvatures $$\kappa_1,\kappa_2$$, and

$$
\det S=\kappa_1\kappa_2=K.
$$

The symmetry $$S_{12}=S_{21}$$ is not assumed. It is the normal part of $$d(dY)=0$$:

$$
\beta_1\wedge\theta^1+\beta_2\wedge\theta^2=(S_{12}-S_{21})\,\theta^1\wedge\theta^2=0.
$$

### The Gauss equation

With the wedge rule,

$$
\beta_1\wedge\beta_2
=(S_{11}\theta^1+S_{12}\theta^2)\wedge(S_{21}\theta^1+S_{22}\theta^2)
=(S_{11}S_{22}-S_{12}S_{21})\,\theta^1\wedge\theta^2
=K\,\theta^1\wedge\theta^2 .
$$

Combining this with $$d\boldsymbol{\omega}=\beta_1\wedge\beta_2$$ gives

$$
d\boldsymbol{\omega}=K\,\theta^1\wedge\theta^2=K\det\Phi\;ds\wedge dt,
$$

or, in components,

$$
K\det\Phi=\operatorname{curl}\boldsymbol{\omega},
\qquad
\operatorname{curl}\boldsymbol{\omega}=\partial_s\omega_t-\partial_t\omega_s .
$$

This is the **Gauss equation**. It is the bridge we wanted. The left side was obtained using the embedding — the normal $$\mathbf{N}$$ and the shape operator $$S$$. The right side is computed from the coframe $$\theta^1,\theta^2$$ alone, through the connection $$\boldsymbol{\omega}$$. Therefore $$K$$ depends only on the metric. That is the _Theorema Egregium_, and it is why a kirigami sheet whose deployed metric $$\Phi^{\mathsf T}\Phi$$ we know has a known $$K$$, whatever its tiles do in space.

### Curvature as circulation

By Stokes' theorem, for any region $$D$$ of blocks on which the frame is smooth,

$$
\oint_{\partial D}\boldsymbol{\omega}=\iint_D K\,dA .
$$

The left side has a direct meaning: it is the angle by which a vector, parallel transported once around $$\partial D$$, comes back turned relative to the frame. This is the **holonomy** of the loop. On the unit sphere, a spherical triangle with area $$1/8$$ of the sphere has holonomy $$\pi/2$$, exactly as in panel (d) of the figure. Curvature is the turning that cannot be removed by any choice of frame.

## 7. Back to the kirigami sheet

Everything so far holds for any coframe. The lattice law supplies a particular one,

$$
\Phi=\cos\phi\,\nabla X+\sin\phi\,\operatorname{cof}\nabla X,
$$

and we only have to compute the curls of its rows.

### Curls of the two building blocks

The rows of $$\nabla X$$ are gradients $$(\partial_sX_a,\partial_tX_a)$$, so their curls vanish:

$$
\operatorname{curl}(\nabla X)=0.
$$

The rows of

$$
\operatorname{cof}\nabla X=
\begin{pmatrix}
\partial_tX_2&-\partial_sX_2\\
-\partial_tX_1&\partial_sX_1
\end{pmatrix}
$$

have curls $$-\Delta X_2$$ and $$\Delta X_1$$. Hence

$$
\operatorname{curl}(\operatorname{cof}\nabla X)=J\Delta X,
\qquad
\Delta X=\partial_s^2X+\partial_t^2X .
$$

The compact lattice being harmonic, $$\Delta X=0$$, is exactly the condition that $$\operatorname{cof}\nabla X$$ has no torsion.

### The product rule

For a scalar $$f$$ and a row $$\mathbf{m}$$,

$$
\operatorname{curl}(f\mathbf{m})
=f\operatorname{curl}\mathbf{m}+\mathbf{m}\cdot J\nabla f .
$$

Applying this with $$f=\cos\phi$$ and $$f=\sin\phi$$ gives

$$
\mathbf{q}
=\underbrace{\sin\phi\,J\Delta X}_{\text{tile part}}
+\underbrace{\partial_\phi\Phi\,J\nabla\phi}_{\text{opening part}},
\qquad
\partial_\phi\Phi=-\sin\phi\,\nabla X+\cos\phi\,\operatorname{cof}\nabla X .
$$

Inserting this into $$\boldsymbol{\omega}=-\Phi^{\mathsf T}\mathbf{q}/\det\Phi$$ and then into $$K\det\Phi=\operatorname{curl}\boldsymbol{\omega}$$ gives the formula at the top of the post.

### The two parts have different origins

Because $$\boldsymbol{\omega}$$ is linear in $$\mathbf{q}$$, it splits exactly:

$$
\boldsymbol{\omega}=\boldsymbol{\omega}_{\text{tile}}+\boldsymbol{\omega}_{\text{open}}.
$$

- The **tile part** comes from $$\Delta X$$, the Laplacian of the compact lattice. It measures how the shapes of the tiles vary across the pattern. A uniform pattern has $$\Delta X=0$$ and no tile part.
- The **opening part** comes from $$\nabla\phi$$, the gradient of the opening. It measures how the opening varies from block to block. A uniform opening has $$\nabla\phi=0$$ and no opening part.

This split is the practical content of the formula. It says that a kirigami sheet can curve for two independent reasons: because its tiles change shape across the sheet, or because its openings change across the sheet.

### The fold at a quarter turn

The opening part has a sign that depends on the opening itself. Its weight is

$$
\partial_\phi\Phi=-\sin\phi\,\nabla X+\cos\phi\,\operatorname{cof}\nabla X .
$$

Every $$2\times2$$ matrix splits into a conformal part (a rotation followed by a scaling) and an anticonformal part (a reflection followed by a scaling). Writing those parts of $$\nabla X$$ as $$\mathcal{C}$$ and $$\mathcal{N}$$ gives

$$
\partial_\phi\Phi=(\cos\phi-\sin\phi)\,\mathcal{C}-(\cos\phi+\sin\phi)\,\mathcal{N}.
$$

The conformal weight changes sign at the **fold**

$$
\phi=\frac{\pi}{4},
$$

where a block of any shape has its largest area. For a block with a nonzero conformal part, the same opening gradient therefore curves a state below the fold one way and a state above it the other way. This is why one compact pattern can produce both a bowl and a saddle: in the bowl the openings lie below the fold and the opening part adds to the tile part; in the saddle they lie above it, and the opening part turns around and outweighs the tile part.

### Two checks

**Uniform pattern.** If $$\nabla X$$ is constant and $$\phi$$ is constant, then $$\Delta X=0$$ and $$\nabla\phi=0$$, so $$\mathbf{q}=0$$, $$\boldsymbol{\omega}=0$$, and $$K=0$$. The sheet stays flat at every opening, as it must.

**Reclosure at $$\phi=\pi/2$$.** In the reconfigured compact state, $$\Phi=\operatorname{cof}\nabla X$$ and $$\mathbf{q}=J\Delta X$$. Using $$(\operatorname{cof}\nabla X)^{\mathsf T}J=J\nabla X^{\mathsf T}$$ and $$\operatorname{curl}(J\mathbf{v})=\operatorname{div}\mathbf{v}$$,

$$
\boldsymbol{\omega}
=-\frac{J\,\nabla X^{\mathsf T}\Delta X}{\det\nabla X},
\qquad
K\det\nabla X
=-\operatorname{div}\!\left(\frac{\nabla X^{\mathsf T}\Delta X}{\det\nabla X}\right).
$$

The curvature of the reconfigured state is the divergence of a field built from the planar compact lattice. By the divergence theorem, the total curvature inside a region is the flux of that field through its boundary; over the whole sheet, it is decided at the compact outline. This is the reclosure law of the paper. It also explains a limitation: a compact rectangle cannot be reconfigured onto a sphere with all vertices on the target. The sides of a rectangle do not turn, so the angle defects along each relevant chain must sum to zero; on a positively curved surface they cannot. The detailed chain identity is in the paper; the point here is that the Gauss equation is not merely a formula for $$K$$ — it constrains which shape changes are possible.

## 8. A numerical check on a saddle

![A saddle state and the connection on a loop of blocks.]({{ '/assets/img/blog/kirigami-gauss/saddle.png' | relative_url }})

<div class="caption">
(a) The compact sheet, with block centres $X(s,t)$ (grey dots) and a loop one ring inside the boundary (green). (b) The same sheet deployed into a saddle. (c) The index lattice, with the connection $\boldsymbol{\omega}$ at every block of the loop, split into its tile part (orange) and opening part (blue). The circled block is $(s,t)=(4,2)$.
</div>

The formula is abstract, so it is worth seeing it produce numbers. The following example is the saddle state of a $$10\times10$$ bowl–saddle sheet, with $$9\times9$$ blocks. At the block $$(s,t)=(4,2)$$ on the bottom side of the loop, the compact data are

$$
X_{4,2}=\begin{pmatrix}0.000\\ -2.071\end{pmatrix},
\qquad
\nabla X=\begin{pmatrix}1.094&0.000\\ 0.000&0.997\end{pmatrix},
\qquad
\Delta X=\begin{pmatrix}0.000\\ 0.053\end{pmatrix}.
$$

The measured opening and its gradient are

$$
\phi=0.404\pi,
\qquad
\nabla\phi=\begin{pmatrix}0.000\\ 0.116\end{pmatrix}.
$$

With $$\operatorname{cof}\nabla X=\operatorname{diag}(0.997,1.094)$$,

$$
\Phi=\cos\phi\,\nabla X+\sin\phi\,\operatorname{cof}\nabla X
=\begin{pmatrix}1.278&0.000\\ 0.000&1.342\end{pmatrix},
\qquad
\det\Phi=1.714 .
$$

The two parts of the torsion are

$$
\mathbf{q}_{\text{tile}}=\sin\phi\,J\Delta X=\begin{pmatrix}-0.051\\ 0\end{pmatrix},
\qquad
\mathbf{q}_{\text{open}}=\partial_\phi\Phi\,J\nabla\phi=\begin{pmatrix}+0.087\\ 0\end{pmatrix}.
$$

They have opposite signs because this saddle opens beyond the fold, so $$\partial_\phi\Phi$$ is negative: a block's sides shorten as it opens further. The connection is therefore

$$
\boldsymbol{\omega}_{\text{tile}}=\begin{pmatrix}+0.038\\ 0\end{pmatrix},
\qquad
\boldsymbol{\omega}_{\text{open}}=\begin{pmatrix}-0.065\\ 0\end{pmatrix}.
$$

Walking along the bottom side of the loop, a parallel vector turns by $$+0.038$$ per block from the tiles and by $$-0.065$$ per block from the opening; the opening wins.

Repeating this at every block of the loop and adding $$\boldsymbol{\omega}\cdot\delta(s,t)$$ over its 16 steps gives:

| Contribution                                            | Circulation around the loop |
| ------------------------------------------------------- | --------------------------: |
| tile part $$\oint\boldsymbol{\omega}_{\text{tile}}$$    |                  $$+0.495$$ |
| opening part $$\oint\boldsymbol{\omega}_{\text{open}}$$ |                  $$-0.817$$ |
| Gauss law $$\oint\boldsymbol{\omega}$$                  |                  $$-0.322$$ |
| measured $$\iint K\,dA$$ from angle defects             |                  $$-0.293$$ |

The measured value is the sum of the angle defects of the deployed block-centre lattice inside the loop. In the discrete setting, the integral of $$K$$ over a small region is the **angle defect**: for a vertex where tiles meet, subtract the sum of the tile angles from $$2\pi$$. The law gives $$-0.322$$ and the angle defects give $$-0.293$$; the difference is the expected discretisation error. The tiles alone would curve this loop positively, like a bowl. The opening part, negative because the saddle lies beyond the fold, outweighs them. This is the mechanism behind the bowl–saddle pair in the paper.

## 9. What is exact, and what is not

The derivation has two layers.

- **Sections 2–6 are exact differential geometry** for a smooth coframe. No approximation is made in Cartan's structure equations, in the definition of the shape operator, or in the Gauss equation.
- **The lattice law is exact for a uniform pattern** and holds up to second differences of the tile shapes for an optimised pattern. The derivatives $$\nabla X$$, $$\Delta X$$, and $$\nabla\phi$$ are computed by central differences on the block lattice, with an error that falls as $$M^{-2}$$ for an $$M\times M$$ pattern. So the formula gives a block-scale average of $$K$$, not a pointwise exact value at every point of a tile.

The rotation $$\gamma$$ drops out of $$K$$: changing the frame changes $$\boldsymbol{\omega}$$ by a gradient, and $$d(d\gamma)=0$$, so $$d\boldsymbol{\omega}$$ is unchanged. This is why the paper can work with $$\Phi$$ rather than $$R(\gamma)\Phi$$.

For reference, here is the dictionary of symbols:

| Symbol                       | Geometry                   | Kirigami meaning                                                        |
| ---------------------------- | -------------------------- | ----------------------------------------------------------------------- |
| $$(s,t)$$                    | coordinates on the surface | block indices, one unit per tile step                                   |
| $$\Phi$$                     | coframe matrix             | compact lattice $$\nabla X$$ opened by $$\phi$$                         |
| $$\Phi^{\mathsf T}\Phi$$     | metric                     | lengths and angles of deployed blocks                                   |
| $$\det\Phi$$                 | area density               | deployed block area                                                     |
| $$\gamma$$                   | choice of frame            | common rotation of a block; drops out of $$K$$                          |
| $$\mathbf{q}$$               | torsion of the coframe     | closure defect, from $$\Delta X$$ (tiles) and $$\nabla\phi$$ (openings) |
| $$\boldsymbol{\omega}$$      | Levi-Civita connection     | how the block frames must turn to close                                 |
| $$\oint\boldsymbol{\omega}$$ | holonomy                   | total curvature inside a loop of blocks                                 |
| $$K$$                        | Gaussian curvature         | of the deployed or reconfigured state                                   |

The one-sentence version: **a kirigami sheet curves because its deployed coframe cannot be integrated, and the Gauss equation converts that closure failure into Gaussian curvature.** The formula separates the failure into a tile part, controlled by the Laplacian of the compact lattice, and an opening part, controlled by the gradient of the opening and by which side of the fold $$\phi=\pi/4$$ the sheet lies on.

## Further reading

- Q. Jiang and G. P. T. Choi, _A unified geometric design framework for kirigami structures_, [arXiv:2608.30032](https://arxiv.org/abs/2608.30032). The curvature law, the reclosure law, and the bowl–saddle example are in the main text and the SI Appendix.
- M. P. do Carmo, _Differential Geometry of Curves and Surfaces_, Prentice Hall, 1976. A standard introduction to coframes, connections, and the Gauss equation.
- K. Crane, _Discrete Differential Geometry: An Applied Introduction_, [course notes](https://www.cs.cmu.edu/~kmcrane/Projects/DDG/paper.pdf), 2018. A geometric, computation-friendly treatment of the shape operator and discrete curvature.
- Y. Zheng, I. Niloy, P. Celli, I. Tobasco, and P. Plucinsky, "Continuum field theory for the deformations of planar kirigami," _Phys. Rev. Lett._ **128**, 208003 (2022), [doi:10.1103/PhysRevLett.128.208003](https://doi.org/10.1103/PhysRevLett.128.208003). The continuum cell law behind the lattice law.

_Figures are adapted from the paper and its supplementary primer. Thanks to Gary P. T. Choi for many discussions about the geometry of kirigami, and for the collaboration that produced the paper this post is based on._
