# Parte analítica (antes do controle)

## 1. Modelos

- NL: `M(q) q'' + C(q,q') q' + D q' + g(q) = f`, estado `[q'; q]`.
  Os testes confirmam que `C q'` e `g` do artigo coincidem com o Lagrangiano.
- qLPV: `x' = A(l(t)) x + B(l(t)) f`; LTI: `A(l0)`.
- Equilíbrio: `f = [0, 0, -m g]`. "u = 0" significa desvio nulo desse ponto.

## 2. Solução analítica em malha aberta

Com `x = V z`, degrau `u` e `b = V^-1 B`:

$$
z_i(t)=e^{\lambda_i t}z_i(0)+\frac{e^{\lambda_i t}-1}{\lambda_i}b_iu,\qquad
\lambda_i=0:\; z_i(t)=z_i(0)+b_iut
$$

Para os eixos x e y: termo constante/rampa (λ=0), senoide pouco amortecida (par
complexo) e exponencial rápida (atrito).

## 3. Estabilidade, controlabilidade, observabilidade

- Cada subsistema tem um autovalor simples em 0 e os demais no semiplano
  esquerdo: estável no sentido de Lyapunov, não assintoticamente.
- Os três zeros do sistema completo são semissimples (subsistemas desacoplados).
- Postos completos para l em [0,1; 1,0] m: a decomposição de Kalman é trivial.
  Os condicionamentos dependem da escala dos estados.

Prova para qualquer l > 0 (boa para o artigo)

Para o eixo x (y é análogo), com $\mathbf x=[\dot x,\ \dot\theta,\ x,\ \theta]^T$.

Controlabilidade: suponha $w^T[\lambda I-A \mid B]=0$.

De $w^TB=0$ vem $w_1=w_2/l$.
Das colunas de $\dot x$, $\dot\theta$ e $x$ vêm $w_3=\lambda w_1$, $w_4=\lambda w_2$ e $\lambda w_3=0$.
Logo $\lambda^2 w_1=0$.
A coluna de $\theta$ dá $w_1(\lambda^2 l+g)=0$.

Como $g\neq0$, as duas condições só valem juntas se $w_1=0$. Então $w=0$ e o posto é 4.

Observabilidade: suponha $[\lambda I-A;\,C]\,v=0$.

$Cv=0$ dá $v_3=0$, e daí $v_1=\lambda v_3=0$.
A equação de $\dot x$ dá $\frac{mg}{M_x}v_4=0$, logo $v_4=0$.
Por fim, $v_2=\lambda v_4=0$.

Então $v=0$ e o posto é 4. O içamento sai do mesmo modo, com posto 2.

## 4. Previsões para o erro dos modelos

- Amplitude finita (um plano de balanço): `w = w0 (1 - th0²/16)`.
  l = 0,55 m: th0 = 5°: previsto 4,2263, medido 4,2256 rad/s;
  th0 = 30°: previsto 4,156, medido 4,137 rad/s.
- Içamento: o qLPV descarta `2 l' th'`. Com l variando devagar, a amplitude
  real segue aproximadamente `l^(-3/4)`, e a do qLPV `l^(+1/4)`.

## 5. Perfis, tau = t/T

| perfil                | s(tau)                    | pico s' | pico s'' |
| --------------------- | ------------------------- | ------- | -------- |
| trapézio (beta = 1/3) | parábola, reta, parábola  | 1,5     | 4,5      |
| quíntico              | 10t³ - 15t⁴ + 6t⁵         | 1,875   | 5,77     |
| grau 7                | 35t⁴ - 84t⁵ + 70t⁶ - 20t⁷ | 2,19    | 7,5      |

`v_max = pico_s' Δ/T`, `a_max = pico_s'' Δ/T²`. O mesmo T é usado nos três
perfis: o maior entre os limites de v, a (`g·theta_max`) e 2 períodos pendulares.

## 6. Feedforward por planicidade (l constante no trecho x,y)

Com `p = x + l th`:

$$\theta_r=-\ddot p/g,\quad x_r=p+\tfrac{l}{g}\ddot p$$
$$u_{ff,x}=(M_x+m)\ddot p+D_x\dot p+\tfrac{l}{g}\left(M_xp^{(4)}+D_x\dddot p\right)$$
$$u_{ff,l}=(M_l+m)\ddot l+D_l\dot l-mg$$

No quíntico o jerk salta nas pontas, então `p^(4)` teria impulsos (omitidos na
simulação). No trapézio o feedforward não é definido.
