---
layout: post
title: "One block of a kirigami saddle: the curvature law, step by step"
date: 2026-11-13 10:00:00 +0800
description: "An introduction to the kirigami curvature law through one worked example: six small computations at one block of a real saddle design, each with a picture of what the number means."
tags: [kirigami, differential geometry, Gauss equation, tutorial]
categories: [research]
thumbnail: assets/img/blog/kirigami-saddle/ladder.png
toc:
  sidebar: left
  collapse: auto
---

<!-- In Markdown paragraphs and tables, inline math uses $$...$$ rather than $...$ because kramdown's GFM parser treats underscores inside $...$ as emphasis. Kramdown converts inline $$...$$ to \(...\), which MathJax renders inline; display equations use $$...$$ on their own lines. Inside raw HTML blocks such as the captions, \(...\) is written directly. -->

A kirigami sheet is made of flat, rigid tiles, and yet it can deploy into a bowl or a saddle. In our paper, [_A unified geometric design framework for kirigami structures_](https://arxiv.org/abs/2608.30032) (with Gary P. T. Choi), the Gaussian curvature $$K$$ of the deployed sheet follows from the compact pattern and from how far each part of it has opened:

$$
\begin{gathered}
\Phi=\cos\phi\,\nabla X+\sin\phi\,\operatorname{cof}\nabla X,
\qquad
\mathbf{q}=\underbrace{\sin\phi\,J\Delta X}_{\text{tile part}}+\underbrace{\partial_\phi\Phi\,J\nabla\phi}_{\text{opening part}},\\
\boldsymbol{\omega}=-\frac{\Phi^{\mathsf T}\mathbf{q}}{\det\Phi},
\qquad
K\det\Phi=\operatorname{curl}\boldsymbol{\omega}.
\end{gathered}
$$

This post is an introduction to that law for readers who are new to the work. It does no general theory. It takes one block of one real saddle, evaluates the formula there in six small steps, and shows each number as something you can draw.

You need matrices, partial derivatives, and the picture of rotating-squares kirigami. No differential geometry is assumed; the three terms that come from it (coframe, torsion, connection) are introduced as they appear.

## The sheet and its blocks

![The compact sheet, the deployed saddle, and the connection on a loop of blocks.]({{ '/assets/img/blog/kirigami-saddle/overview.png' | relative_url }}){: style="width: 100%; height: auto;"}

<div class="caption">
(a) The compact sheet. Tiles that turn by \(+\phi\) are orange and tiles that turn by \(-\phi\) are blue; grey dots are the block centres. Black dot: the block \((s,t)=(4,2)\); orange dots: its four neighbours. Dark line: the blocks with \(t=2\); green line: the blocks with \(t=3\); pale green band: a loop one ring inside the boundary. (b) The same sheet deployed into a saddle, with the same two lines and the same loop. (c) The lattice of blocks, with \(\boldsymbol{\omega}\) drawn as an arrow at every block of the loop: tile part in orange, opening part in blue. The circled block is \((4,2)\).
</div>

The design is the saddle state of a $$10\times10$$ bowl–saddle sheet from the paper. Its tiles are grouped into overlapping $$2\times2$$ **blocks**, which gives $$9\times9$$ blocks, numbered $$s,t=0,\dots,8$$.

- $$X(s,t)\in\mathbb{R}^2$$ is the centre of a block in the compact, flat state.
- $$Y(s,t)\in\mathbb{R}^3$$ is its centre in the deployed state.
- $$\phi(s,t)$$ is the **opening** of the block: its tiles have turned by $$\pm\phi$$ from the compact state. At $$\phi=0$$ the sheet is compact; $$\phi=\pi/4$$ is called the **fold**.

We follow the block $$(s,t)=(4,2)$$, the black dot. A step in $$+s$$ moves along the dark line $$t=2$$, from $$(4,2)$$ to $$(5,2)$$; a step in $$+t$$ moves up to the green line $$t=3$$. The block sits on the vertical symmetry axis of the sheet, which makes several numbers vanish and keeps the arithmetic short.

## Step 1: the compact stencil

Read the block centre and its four neighbours from the compact state:

$$
\begin{gathered}
X_{4,2}=\begin{pmatrix}0.000\\ -2.071\end{pmatrix},\qquad
X_{3,2}=\begin{pmatrix}-1.094\\ -2.069\end{pmatrix},\quad
X_{5,2}=\begin{pmatrix}1.094\\ -2.068\end{pmatrix},\\[4pt]
X_{4,1}=\begin{pmatrix}0.000\\ -3.043\end{pmatrix},\quad
X_{4,3}=\begin{pmatrix}0.000\\ -1.049\end{pmatrix}.
\end{gathered}
$$

Central differences give the Jacobian (one column per index direction) and the Laplacian:

$$
\begin{aligned}
\nabla X&=\tfrac12\big[X_{5,2}-X_{3,2}\ \ \ X_{4,3}-X_{4,1}\big]
=\begin{pmatrix}1.094&0.000\\ 0.000&0.997\end{pmatrix},\\[4pt]
\Delta X&=X_{5,2}+X_{3,2}+X_{4,3}+X_{4,1}-4X_{4,2}
=\begin{pmatrix}0.000\\ 0.053\end{pmatrix}.
\end{aligned}
$$

![The compact tiles around the block (4,2), with the steps to its four neighbours.]({{ '/assets/img/blog/kirigami-saddle/stencil.png' | relative_url }}){: style="width: 70%; height: auto; display: block; margin: 0 auto;"}

<div class="caption">
The compact tiles around the block \((4,2)\). A block centre sits where four tiles meet, so the step between two block centres is the size of the tiles between them. Along \(s\) the two steps are equal, \(1.094\). Along \(t\) the step below is \(0.972\) and the step above is \(1.021\).
</div>

**What it means.** The diagonal of $$\nabla X$$ holds the average compact steps: $$a=1.094$$ along $$s$$ and $$b=0.997$$ along $$t$$. The Laplacian says how the steps _change_ across the block. Along $$s$$ nothing changes, so its first component is zero. Along $$t$$ the step grows from $$0.972$$ to $$1.021$$: the tiles above the block are taller than the tiles below it. The second component of $$\Delta X$$ is this difference, up to a small correction. A uniform pattern has $$\Delta X=0$$.

## Step 2: the opening

The measured openings on the same stencil are $$\phi_{4,2}=0.404\pi$$, $$\phi_{3,2}=\phi_{5,2}=0.397\pi$$, $$\phi_{4,1}=0.354\pi$$ and $$\phi_{4,3}=0.428\pi$$, so

$$
\phi=0.404\pi\quad(\cos\phi=0.298,\ \sin\phi=0.955),
\qquad
\nabla\phi=\begin{pmatrix}0.000\\ 0.116\end{pmatrix}.
$$

**What it means.** The saddle is opened beyond the fold ($$\phi>\pi/4$$), and it is more open towards the middle: on the line $$t=3$$ the opening is larger than on the line $$t=2$$ by about $$0.116$$.

## Step 3: the coframe, or the shadow of a turned tile

Let $$J=\begin{pmatrix}0&-1\\ 1&0\end{pmatrix}$$ be the quarter turn and $$\operatorname{cof}A=JAJ^{\mathsf T}$$ the cofactor matrix. Here $$\operatorname{cof}\nabla X=\operatorname{diag}(0.997,\,1.094)$$, and the **lattice law** of the paper gives

$$
\Phi=\cos\phi\,\nabla X+\sin\phi\,\operatorname{cof}\nabla X
=\begin{pmatrix}1.278&0.000\\ 0.000&1.342\end{pmatrix},
\qquad
\det\Phi=1.714 .
$$

**What it means.** Each block carries its own pair of orthonormal directions $$\mathbf{E}_1,\mathbf{E}_2$$ in the deployed surface, the **block frame**: the directions from which its tiles have turned by $$\pm\phi$$. The columns of $$\Phi$$ are the deployed steps $$\partial_sY$$ and $$\partial_tY$$ written in that frame. (Read by rows instead, $$\Phi$$ is called the _coframe_; that is only a name for "components of a step in the block frame".) At our block,

$$
\lambda_1=a\cos\phi+b\sin\phi=1.278,
\qquad
\lambda_2=b\cos\phi+a\sin\phi=1.342 .
$$

The first formula has a picture. Two neighbouring tiles turn by $$+\phi$$ and $$-\phi$$ about the hinge they share, and the vector between their centres comes out as $$a\cos\phi+b\sin\phi$$ along $$\mathbf{E}_1$$: the **shadow of an $$a\times b$$ tile turned by $$\phi$$**.

<div class="mb-3">
<video controls loop muted playsinline preload="none" style="width: 100%; border-radius: 6px" poster="{{ '/assets/img/blog/kirigami-saddle/poster_shadow.png' | relative_url }}">
  <source src="{{ '/assets/video/blog/kirigami-saddle/shadow.mp4' | relative_url }}" type="video/mp4">
</video>
</div>
<div class="caption">
The step between blocks as the shadow of a turned tile. The shadow is longest near the fold. Past the fold, opening further makes it shorter: at our block the slope is \(\partial_\phi\lambda_1=-a\sin\phi+b\cos\phi=-0.747\).
</div>

A check against the deployed state: measured directly from $$Y$$, the two steps are $$1.290$$ and $$1.363$$, against $$1.278$$ and $$1.342$$ from the law. The law holds to $$1$$–$$2\%$$ at this block.

## A ladder between two lines

The next two steps need one picture, so here it is first. Take the cells between the line $$t=2$$ and the line $$t=3$$. They form a ladder.

![A ladder of cells between two lines of blocks, drawn with parallel frames and then closed.]({{ '/assets/img/blog/kirigami-saddle/ladder.png' | relative_url }}){: style="width: 100%; height: auto;"}

<div class="caption">
The ladder (schematic; the miss is exaggerated). Left: all block frames parallel. Right: each frame turned against the previous one until the cells close.
</div>

- The **lower rail** is the line $$t=2$$. Each of its steps has length $$\lambda_1$$ and points along $$\mathbf{E}_1$$ of its block.
- The **rungs** are the steps in $$t$$. Each has length $$\lambda_2$$ and points along $$\mathbf{E}_2$$.
- The **upper rail** is the line $$t=3$$. Its steps have length $$\lambda_1+d$$, where $$d$$ is the change of the step from one line to the next.

Draw the ladder as if all block frames were parallel (left). Then all rungs are parallel, and the upper rail **misses** by $$d$$ at every rung: the cells do not close. The real sheet is closed, so the frames cannot be parallel. A cell closes when the frame of each block is turned against the frame of the previous one (right) by

$$
\text{turning per block}=\frac{\text{miss}}{\text{rung}}=\frac{\lvert d\rvert}{\lambda_2}.
$$

The red arrow is a vector $$\mathbf{V}$$ carried along the line without turning it, a _parallel_ vector, and $$\psi$$ is its angle from $$\mathbf{E}_1$$. The vector does not turn; the frames do, so $$\psi$$ changes from block to block.

The two names from differential geometry are now easy. The **torsion** $$\mathbf{q}$$ is the miss, with a sign: $$q_1=-d$$. The **connection** $$\boldsymbol{\omega}$$ is the change of $$\psi$$ per step, which is the turn that closes one cell: $$\omega_s=d/\lambda_2$$. In general

$$
q_a=\partial_s\Phi_{a2}-\partial_t\Phi_{a1},
\qquad
\boldsymbol{\omega}=-\frac{\Phi^{\mathsf T}\mathbf{q}}{\det\Phi},
$$

and at our block, where $$\Phi$$ is diagonal, the second formula reduces to $$\omega_s=-q_1/\lambda_2=d/\lambda_2$$.

The step $$\lambda_1=a\cos\phi+b\sin\phi$$ can change from one line to the next for two reasons: the tiles change ($$b$$), or the opening changes ($$\phi$$). Steps 4 and 5 take them one at a time.

## Step 4: the tile part

Keep the opening fixed and let only the tiles change. This is the first term of the torsion:

$$
\begin{aligned}
\mathbf{q}_{\text{tile}}&=\sin\phi\,J\Delta X=\begin{pmatrix}-0.051\\ 0\end{pmatrix},\\[4pt]
\boldsymbol{\omega}_{\text{tile}}&=-\frac{\Phi^{\mathsf T}\mathbf{q}_{\text{tile}}}{\det\Phi}
=-\frac{1}{1.714}\begin{pmatrix}1.278\times(-0.051)\\ 0\end{pmatrix}
=\begin{pmatrix}+0.038\\ 0\end{pmatrix}.
\end{aligned}
$$

**What it means.** From Step 1, the tiles on the line $$t=3$$ are taller by $$\Delta X_2=0.053$$. The height $$b$$ enters the shadow as $$b\sin\phi$$, so the step on the upper rail is longer by $$d_{\text{tile}}=0.955\times0.053=+0.051$$. The upper rail is too long, and the frames must turn clockwise by $$0.051/1.342=0.038$$ per block to close the cells.

<div class="mb-3">
<video controls loop muted playsinline preload="none" style="width: 100%; border-radius: 6px" poster="{{ '/assets/img/blog/kirigami-saddle/poster_tile.png' | relative_url }}">
  <source src="{{ '/assets/video/blog/kirigami-saddle/tile.mp4' | relative_url }}" type="video/mp4">
</video>
</div>
<div class="caption">
Tile part, with the real numbers of the block \((4,2)\) repeated on every cell. With parallel frames the upper rail is too long by \(0.051\) at every rung (red). Turning each frame clockwise by \(0.038\) closes the cells: \(\omega_{\text{tile}}=+0.038\).
</div>

## Step 5: the opening part

Now keep the tiles fixed and let only the opening change. This is the second term:

$$
\mathbf{q}_{\text{open}}=\partial_\phi\Phi\,J\nabla\phi=\begin{pmatrix}+0.087\\ 0\end{pmatrix},
\qquad
\boldsymbol{\omega}_{\text{open}}=-\frac{\Phi^{\mathsf T}\mathbf{q}_{\text{open}}}{\det\Phi}=\begin{pmatrix}-0.065\\ 0\end{pmatrix},
$$

with $$\partial_\phi\Phi=-\sin\phi\,\nabla X+\cos\phi\,\operatorname{cof}\nabla X=\operatorname{diag}(-0.747,\,-0.625)$$.

**What it means.** From Step 2, the line $$t=3$$ is more open by $$0.116$$. From Step 3, past the fold the shadow shrinks with the opening, with slope $$-0.747$$. So the step on the upper rail is shorter by $$d_{\text{open}}=-0.747\times0.116=-0.087$$. The upper rail falls short, and the frames must turn counter-clockwise by $$0.087/1.342=0.065$$ per block.

<div class="mb-3">
<video controls loop muted playsinline preload="none" style="width: 100%; border-radius: 6px" poster="{{ '/assets/img/blog/kirigami-saddle/poster_opening.png' | relative_url }}">
  <source src="{{ '/assets/video/blog/kirigami-saddle/opening.mp4' | relative_url }}" type="video/mp4">
</video>
</div>
<div class="caption">
Opening part. Same tiles on both lines, the line \(t=3\) more open. The upper rail falls short by \(0.087\), and the frames turn counter-clockwise by \(0.065\): \(\omega_{\text{open}}=-0.065\).
</div>

The sign of this part is the sign of the slope $$\partial_\phi\lambda_1$$, and the slope changes sign at the fold. In the bowl state of the same sheet the openings lie below the fold, the shadow _grows_ with the opening, and a gradient $$\nabla\phi$$ of the same sign turns the frames the other way.

The real block has both effects at once, and they add:

$$
\omega_s=\omega_{\text{tile},s}+\omega_{\text{open},s}=+0.038-0.065=-0.027,
\qquad
\omega_t=0 .
$$

These are the orange and blue arrows at the circled block of panel (c) in the first figure.

<div class="mb-3">
<video controls loop muted playsinline preload="none" style="width: 100%; border-radius: 6px" poster="{{ '/assets/img/blog/kirigami-saddle/poster_both.png' | relative_url }}">
  <source src="{{ '/assets/video/blog/kirigami-saddle/both.mp4' | relative_url }}" type="video/mp4">
</video>
</div>
<div class="caption">
Both together: net miss \(0.036\), net turning \(0.027\) counter-clockwise, \(\omega=-0.027\). At this block the opening wins.
</div>

## Step 6: the circulation, or what is left after a full loop

A frame that turns is not yet curvature: in the flat plane the frame of polar coordinates turns as well, and around any closed loop its turning adds up to zero. Curvature is the turning that does _not_ add up to zero.

Repeat Steps 1–5 at every block of the loop and add $$\boldsymbol{\omega}\cdot\delta(s,t)$$ over its 16 steps, counter-clockwise:

|                                                         |     bottom |      right |        top |       left |       loop |
| ------------------------------------------------------- | ---------: | ---------: | ---------: | ---------: | ---------: |
| tile part $$\oint\boldsymbol{\omega}_{\text{tile}}$$    | $$+0.138$$ | $$+0.110$$ | $$+0.138$$ | $$+0.110$$ | $$+0.495$$ |
| opening part $$\oint\boldsymbol{\omega}_{\text{open}}$$ | $$-0.197$$ | $$-0.211$$ | $$-0.197$$ | $$-0.211$$ | $$-0.817$$ |
| law $$\oint\boldsymbol{\omega}$$                        |            |            |            |            | $$-0.322$$ |
| measured $$\iint K\,dA$$                                |            |            |            |            | $$-0.293$$ |

**What it means.** By Stokes' theorem the circulation of $$\boldsymbol{\omega}$$ around a loop is the sum of $$\operatorname{curl}\boldsymbol{\omega}=K\det\Phi$$ over the cells inside, that is, the total curvature $$\iint K\,dA$$ enclosed. Geometrically: carry the vector $$\mathbf{V}$$ once around the loop without turning it, and it comes back turned by $$-0.322$$ relative to where it started. On a flat sheet it would come back unchanged.

The measured value uses nothing from the law. It is the sum of the **angle defects** of the deployed block centres inside the loop: at each block centre, $$2\pi$$ minus the sum of the angles of the triangles that meet there. The law gives $$-0.322$$ and the sheet gives $$-0.293$$.

The split tells you where the curvature comes from. The tile shapes alone would curve this loop positively, like a bowl. The opening part is negative, because the saddle lies beyond the fold, and it is larger. That is how one pattern holds both a bowl and a saddle. On the same loop in the bowl state, whose openings lie below the fold, the tile part is $$+0.29$$ and the opening part is $$+0.11$$: the law gives $$+0.40$$ and the angle defects give $$+0.35$$. The tile part is positive in both states; the opening part changes sign across the fold and decides the outcome.

## What the ladder leaves out

The picture is honest at the block $$(4,2)$$, with three caveats.

- **The ladder repeats one block.** Every cell of the drawn ladder uses the numbers of $$(4,2)$$. On the real line they vary: $$\omega_{\text{open},s}$$ falls from $$-0.065$$ at $$s=4$$ to $$-0.028$$ at $$s=2$$.
- **"Taller tiles" is most of the tile part, not all of it.** Of $$\Delta X_2=0.053$$, the growth of the tile height accounts for $$0.050$$. The rest comes from the compact line $$t=2$$ being slightly curved, which makes the rungs lean. Away from the symmetry axis such leaning terms are larger, and $$\boldsymbol{\omega}$$ has both components.
- **The lattice is coarse.** The measured $$s$$-steps at $$s=4$$ on the lines $$t=1,2,3$$ are $$1.360$$, $$1.290$$ and $$1.271$$: they do shorten towards the middle, by about $$0.045$$ per line, against the $$0.036$$ of the law. The sign and the size are right; the third decimal is not. All derivatives are central differences on a $$9\times9$$ lattice, and their error falls as $$M^{-2}$$ for an $$M\times M$$ pattern.

## The whole computation in a few lines

For readers who want to try it on their own pattern, this is everything Steps 1–5 do at an interior block `(a, b)`, given the block centres `X` (an array of shape `n × m × 2`) and the openings `phi` (shape `n × m`):

```python
import numpy as np

W = np.array([[0.0, -1.0], [1.0, 0.0]])  # the quarter turn J


def connection_parts(X, phi, a, b):
    # Steps 1 and 2: central differences on the stencil
    Xs, Xt = X[a + 1, b] - X[a - 1, b], X[a, b + 1] - X[a, b - 1]
    J = np.column_stack([Xs, Xt]) / 2  # grad X
    L = X[a + 1, b] + X[a - 1, b] + X[a, b + 1] + X[a, b - 1]
    L = L - 4 * X[a, b]  # lap X
    g = np.array([phi[a + 1, b] - phi[a - 1, b],
                  phi[a, b + 1] - phi[a, b - 1]]) / 2  # grad phi
    p = phi[a, b]
    cof = W @ J @ W.T
    Phi = np.cos(p) * J + np.sin(p) * cof  # Step 3
    dPhi = -np.sin(p) * J + np.cos(p) * cof
    q_tile = np.sin(p) * W @ L  # Step 4
    w_tile = -Phi.T @ q_tile / np.linalg.det(Phi)
    q_open = dPhi @ W @ g  # Step 5
    w_open = -Phi.T @ q_open / np.linalg.det(Phi)
    return w_tile, w_open
```

Step 6 is a sum of these two vectors, dotted with the steps, along a closed loop of blocks.

## Summary

| Step | Computation                                                                                             | What you can draw                                                                             |
| ---- | ------------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------- |
| 1    | $$\nabla X$$, $$\Delta X$$ from the compact stencil                                                     | the tile steps $$a,b$$ and how they change                                                    |
| 2    | $$\phi$$, $$\nabla\phi$$                                                                                | how far the block is open, and where it is more open                                          |
| 3    | $$\Phi=\cos\phi\,\nabla X+\sin\phi\,\operatorname{cof}\nabla X$$                                        | the deployed steps: shadows of a turned tile                                                  |
| 4    | $$\mathbf{q}_{\text{tile}}=\sin\phi\,J\Delta X$$, then $$\boldsymbol{\omega}_{\text{tile}}$$            | taller tiles above: the upper rail is too long, the frames turn one way                       |
| 5    | $$\mathbf{q}_{\text{open}}=\partial_\phi\Phi\,J\nabla\phi$$, then $$\boldsymbol{\omega}_{\text{open}}$$ | more opening above, past the fold: the upper rail is too short, the frames turn the other way |
| 6    | $$\oint\boldsymbol{\omega}=\iint K\,dA$$                                                                | the turning left over after a full loop: the curvature inside                                 |

It helps a great deal that the coordinates of a kirigami sheet are integers. A "1-form" is a number on each edge between neighbouring blocks, its "exterior derivative" is a sum around one cell, and Stokes' theorem is the cancellation of the interior edges. Nothing here needs a limit.

## Further reading

- Q. Jiang and G. P. T. Choi, _A unified geometric design framework for kirigami structures_, [arXiv:2608.30032](https://arxiv.org/abs/2608.30032). The lattice law, the curvature law and the bowl–saddle sheet.
- Y. Zheng, I. Niloy, P. Celli, I. Tobasco, and P. Plucinsky, "Continuum field theory for the deformations of planar kirigami," _Phys. Rev. Lett._ **128**, 208003 (2022), [doi:10.1103/PhysRevLett.128.208003](https://doi.org/10.1103/PhysRevLett.128.208003). The continuum cell law behind the lattice law.
- K. Crane, _Discrete Differential Geometry: An Applied Introduction_, [course notes](https://www.cs.cmu.edu/~kmcrane/Projects/DDG/paper.pdf). Frames, connections and curvature, with the discrete picture always in view.
- M. P. do Carmo, _Differential Geometry of Curves and Surfaces_, Prentice Hall, 1976. The classical route to the Gauss equation.

_A note on credit. I brought up the idea behind the curvature law; much of the derivation was then worked out with Anthropic's Claude (Opus 5.5), and the worked example, the ladder picture and the clips of this post were made with Claude (Fable 5.2). The figures and clips use the design data of the paper. Thanks to Gary P. T. Choi for the collaboration that this post is based on._
