# Gray-Scott Reaction-Diffusion model

The Gray-Scott model describes how two chemicals change over time. The continuous pdes are

$$\frac{\partial u}{\partial t} = D_u \nabla^2 u - uv^2 + F(1-u)$$
$$\frac{\partial v}{\partial t} = D_v \nabla^2 v + uv^2 - (F+k)v$$

each parameter indicates

- $D_u$ : diffusion parameter. How chemical naturally spread out into neighboring space.
- $uv^2$ : reaction term. 
- $F, k$ : Feed and kill part. Chemical $u$ is constantly fed into the system at rate $F$, while $v$ decays at rate $(F+k)$

I want to implement this computation with parallel computation: OpenMP! You could see visualizations in various supports; plane, sphere, and torus.
