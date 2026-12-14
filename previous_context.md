compute_diagjordan.m
main.tex

Estrutura do projeto:

 .
├──  LaTex
│ ├──  base.bib
│ ├──  crane_tikz.aux
│ ├──  crane_tikz.tex
│ ├──  delae_en.ldf
│ ├──  delae_pt_BR.ldf
│ ├──  delaedefs.sty
│ ├──  ele223_t1_joefs.pdf
│ ├──  IEEEtran.bst
│ ├──  images
│ ├──  main.aux
│ ├──  main.bbl
│ ├──  main.blg
│ ├──  main.fdb_latexmk
│ ├──  main.fls
│ ├──  main.log
│ ├──  main.out
│ ├──  main.pdf
│ ├──  main.synctex.gz
│ ├──  main.tex
│ └──  ppgeesa.cls
├──  octave
│ ├──  compute_diagjordan.m
│ └──  lugar_das_raizes.csv
├── 󰂺 README.md
└──  texput.log

Enunciado:
"
Informações gerais
Este documento tem como objetivo especi␜car os requisitos a serem atendidos
na elaboração do trabalho ␜nal da disciplina, o qual compreende as seguintes
etapas: modelagem matemática, análise em malha aberta, projeto de um
controlador, projeto de um observador de estados e análise em malha fechada
de um sistema real.
Impreterivelmente o trabalho deve ser:
 feito individualmente;
 elaborado em formato de artigo seguindo o modelo de formatação do
seminário de andamento, disponível na página do PPGEE;
 entregue via Moodle, em duas partes: primeira parte (T1) e a segunda
parte (T2);
 apresentação de 10min em aula (ver cronograma).

Primeira parte - T1
A primeira parte do trabalho consiste de␜nição e caracterização do problema,
evidenciando a importância do sistema escolhido e a sua modelagem matemática. As seguintes seções/itens são obrigatórios:

Título

Introdução: descreva a importância do sistema em questão citando
artigos que fazem uso do mesmo; de␜na os objetivos do trabalho;

Modelo Matemático: demonstre as equações dinâmicas que descrevem o sistema e a respectiva modelagem no espaço de estados; especi␜que estados, entradas e saídas, com suas respectivas unidades;
determine uma função de transferência, polos e zeros e resposta em
malha aberta a uma referência/perturbação apropriada; apresente a
representação do sistema na forma de Jordan/diagonal e a matriz de
transformação utilizada; de␜na o problema de controle.
Segunda parte - T2
A segunda parte do trabalho consiste análise do sistema e projeto dos controladores, evidenciando a resposta temporal do sistema em malha aberta
e o projeto de uma realimentação e observador de estados. As seguintes
seções/itens são obrigatórios:

Resumo: descreva sucintamente o trabalho, evidenciando a metodologia adotada e os resultados encontrados;

Análise em malha aberta:
(a) encontre a resposta temporal deste sistema para condições iniciais
diferentes de zero e para a resposta a uma referência/perturbação
apropriada - degrau, senoide, rampa, etc.;
(b) compare as equações encontradas com simulações (Matlab, Octave, Python);
(c) analise a estabilidade, observabilidade e controlabilidade do sistema; caso o sistema não seja controlável e/ou observável, obtenha
a decomposição de Kalman do mesmo.

Projeto de Controlador:
(a) determine o tipo de controlador a ser utilizado para atingir os
requisitos formulados anteriormente;
(b) projete uma lei de controle por realimentação de estados que atinja
os requisitos de desempenho;
(c) projete um observador de estados que permita implementar o controlador do item anterior assumindo que os estados não estão disponíveis para realimentação; justi␜que a escolha dos polos do observador em relação ao sistema em malha fechada; apresente os
diagramas de simulação e os resultados obtidos; analise criticamente os resultados, comparando o desempenho em malha aberta
e malha fechada sem e com observador de estados.

Conclusão: descreva de forma resumida o que foi realizado no artigo.
Observações
 A entrega da segunda parte se refere ao artigo completo, ou seja, é o
trabalho T1 readequado a partir dos resultados da parte T2. Note que
a introdução deve ser reescrita para evidenciar os novos resultados.
 Não esqueça de incluir referências nas duas partes;
"

Leia os arquivos que te mandei em sua integridade

Fiz a primeira parte do trabalho e agora quero comçar a segunda. Vamos gerar os resultados e depois escrever o resto do artigo seguindo o mesmo estilo de escrita e apresentação dos dados que já utilizei.

Primeiramente, quero criar um plano para executar esse trabalho: pensei em simular um ambiente simples com obstáculos caixa (vou querer plotar ele em latex depois) que exija atuação nos eixos x y e l para desviar, mas que não seja muito difícil (pois o sistema é muito não-linear e vou controlar pelo modelo quasi-lpv desacoplado, também não quero perder muito tempo nisso) .gerar uma um caminho viável, depois gerar uma trajetória que minimize o erro gerado pelo fato de que quero simular o modelo não-linear e controlá-lo utilizando minha versão quasi-lpv desacoplada (é uma boa continuar utilizando octave ou seria melhor migrar para python? uma simulação offline me basta), pensei em trajetórias trapezoidáis (rampas e steps nas variáveis de junta, não necessariamente nos eixos) suavizadas com velocidade e aceleração nulas para cada atuador nos pontos intermediários vindos do caminho calculado (existe uma abordagem melhor para criar uma trajetória que minimize a discrepância de modelo?), preciso que o item "3. Projeto de Controlador" seja adequado para a trajetória gerada, o que estudamos para usar nesse trabalho: Alocação de Polos ($u = r - Kx \implies \dot{x} = (A - BK)x + Br$), Seguimento Feedforward ($u = pr - Kx$) e Seguimento Robusto com Integrador ($u = -Kx + k_a x_a, \ \dot{x}_a = r - Cx$). Talvez então seja necessário seguimento robusto com integrador duplo. Observadores o que estudamos foi Luenberger (Ordem $n$):
$$\dot{\hat{x}} = (A - LC)\hat{x} + Bu + Ly, \quad \dot{e} = (A - LC)e$$, Lyapunov (Ordem $n$):
$F \in \mathbb{R}^{n \times n}$ estável ($\lambda(F) \cap \lambda(A) = \emptyset$), $(F, l)$ controlável:
$$TA - FT = lC \implies \begin{cases} \dot{z} = Fz + TBu + ly \\ \hat{x} = T^{-1}z \end{cases}$$

e

Lyapunov Reduzido (Ordem $n-1$):
$F \in \mathbb{R}^{(n-1)\times(n-1)}$ estável ($\lambda(F) \cap \lambda(A) = \emptyset$), $(F, l)$ controlável:
$$TA - FT = lC \implies \begin{cases} \dot{z} = Fz + TBu + ly \\ \hat{x} = \begin{bmatrix} C \\ T \end{bmatrix}^{-1} \begin{bmatrix} y \\ z \end{bmatrix} \end{cases}$$

quero comparar o desempenho em malha aberta e malha fechada sem e com observador de estados e sempre mostrado os resultados reais do sistema não-linear, faltou alguma coisa para planejar?

Então, como disse, primeiro vamos analisar meu plano antes de executar qualquer coisa. Em um segundo momento, quero gerar os resultados para o item Segunda parte - T2: 2. Análise em malha aberta. Vou deixar resumo e conclusão por último.

Checking which files were uploaded before reading.

Vou ler o main.tex, que não veio no contexto, antes de analisar o plano.

Li o main.tex (980 linhas), o compute_diagjordan.m e o enunciado. A estrutura do seu plano está certa: caminho, trajetória, controle quasi-LPV desacoplado, observadores, e o modelo não linear como planta "real". Abaixo estão o que eu manteria, o que mudaria e o que faltou.

1. Octave ou Python

Eu migraria para Python (numpy/scipy/python-control), porque:

solve_ivp (LSODA/DOP853) é bem melhor que o ode45 do Octave para um modelo de 10 estados com referências suaves e saturações.
O planejador A\* e a verificação de colisão ficam mais simples.
scipy.linalg.solve_sylvester resolve direto a equação $TA - FT = lC$ dos observadores de Lyapunov.
Eu consigo executar e validar o código no meu ambiente antes de te entregar, o que no Octave eu teria que instalar e conferir.

A migração custa pouco: o .m atual tem cerca de 100 linhas úteis, e o fluxo CSV → PGFPlots continua igual. Octave também serviria se você preferir ficar nele.

Para integrar, eu usaria RK4 com passo fixo de 1 ms (ou solve_ivp com max_step). Assim as curvas ficam em grade uniforme, fáceis de decimar para o PGFPlots.

2. Ambiente e caminho

Em repouso ($\theta=0$), $(x,y,l)$ são as coordenadas cartesianas da carga, com $z=-l$. Por isso dá para planejar direto no espaço de juntas.

Para passar sobre uma caixa cujo topo está a uma profundidade $d$ do carro, é preciso $l < d - \text{margem}$. Uma caixa alta obriga a contornar em $x$–$y$. Duas caixas, uma baixa e uma alta, já exigem os três eixos.

Eu inflaria os obstáculos por raio da carga + $l\,\theta_{max}$ + erro de rastreio esperado. Isso liga o planejamento à discrepância do modelo.

Para o caminho, sugiro A\* numa grade 3D de cerca de 5 cm com conectividade 6, seguido de simplificação para os vértices. O resultado é um caminho "Manhattan" (alinhado aos eixos), que reduz o acoplamento entre $\theta_x$ e $\theta_y$. São cerca de 40 linhas e a viabilidade fica verificada por construção.

Para o LaTeX, exporte as caixas como \input{obstacles.tex} e plote vista superior ($x$–$y$) mais vista lateral ($x$–$z$). Duas projeções 2D cabem melhor numa coluna IEEE que um 3D.

3. Trajetória

O seu esquema (ponto a ponto, com $v=a=0$ nos intermediários) está bom, com três ajustes.

a) Troque o trapézio por um perfil suave. O trapézio puro tem degraus de aceleração, e isso excita o modo pendular. Use o quíntico de jerk mínimo, $s(\tau)=10\tau^3-15\tau^4+6\tau^5$. Ele tem $v=a=0$ nas pontas, um pico de velocidade de $1{,}875\,\Delta/T$ e um pico de aceleração de $5{,}77\,\Delta/T^2$.

b) Escolha a duração $T$ de cada segmento pelo modo pendular. $v=a=0$ no waypoint não garante balanço residual nulo. O que importa é o espectro da aceleração em $\omega_0$. Com $\omega_0(l)\approx\sqrt{g(M_x+m)/(M_x l)}$, ou seja 10,1 rad/s em $l=0{,}1$ e 3,2 rad/s em $l=1{,}0$, usar $T\gtrsim 2$–$3$ períodos pendulares ($\approx 1{,}5$ s em $l_0$) deixa o resíduo desprezível. Mova um eixo por vez, ou $l$ separado de $x,y$, para separar escalas de tempo.

c) A abordagem melhor para reduzir a discrepância é planicidade diferencial. No modelo linear, a posição da carga $p = x + l\theta_x$ é saída plana: $\theta=-\ddot p/g$ e $x = p + l\ddot p/g$. Os estados de referência e o esforço de feedforward $u_{ff}$ saem então por inversão exata do modelo, o que exige $p$ com derivadas contínuas até a 4ª (polinômios de grau 7). Com isso o erro que sobra é só o não linear, não a defasagem da dinâmica linear. Input shaping e otimização de trajetória funcionam, mas são desnecessários aqui.

Outras observações sobre a trajetória:

O atrito domina: $\tau = M_x/D_x\approx 0{,}06$ s, então $F\approx D\,v$. Com $\Delta=1$ m e $T=4$ s, o pico é de cerca de 1,2 kN, enquanto o ângulo fica em cerca de 2°. O cenário nominal vai mostrar linear ≈ não linear.
Para exibir a divergência de que o seu resumo fala, faça também um cenário de estresse, mais rápido e com $\theta$ chegando a 15–20°. 4. Controladores

Com o que vocês estudaram, eu montaria uma escada de comparação.

A: $u=pr-Kx$.
B: $u=-Kx+k_a x_a$, com $\dot x_a=r-y$.
C: B mais a referência de estados da trajetória, $u=u_{ff}-K(x-x_{ref})+k_a x_a$. É o $p\,r$ generalizado e mantém $K$ e $k_a$ dentro da matéria da disciplina.
D (opcional): integrador duplo.

Quatro argumentos sustentam essa escada:

Por que o integrador é obrigatório em $l$. $g_{0l}=-mg$ é perturbação constante, e $mg(1-\cos\theta_x\cos\theta_y)$ entra como perturbação extra. Sem integrador (ou $f_{l,ff}=-mg$) há erro estacionário.
Por que o integrador simples não zera o erro em rampa em $x,y$. A realimentação de estados desloca o polo da origem da planta, então a malha fica tipo 0 em relação a $r$. O integrador a leva a tipo 1, e rampa continua com erro constante. Zerar exige integrador duplo ou feedforward de estados. Seu "talvez duplo" procede, mas o C costuma resolver melhor: o integrador duplo reduz margens e pode gerar overshoot e windup nas paradas.
Escolha dos polos. Mantenha o polo rápido do atrito (move-lo custa esforço), amorteça o par pendular (hoje $\zeta\approx0{,}5\%$, constante de tempo de cerca de 51 s) e deixe a banda de posição bem abaixo de $\omega_0$ (cerca de $\omega_0/3$). A banda também limita o quão rápida a trajetória pode ser.
Variação de $l$. Primeiro verifique se um $K$ projetado em $l_0$ continua estável e aceitável na faixa de $l$ do cenário. Se não, faça gain scheduling $K(l)$ com $l$ medido, que é o sentido quasi-LPV. Como $l$ é medido pelo próprio subsistema $L$, isso também vale com observador. 5. Observadores
Luenberger e Lyapunov de ordem plena são o mesmo observador no caso SISO com os mesmos polos, pois $L=T^{-1}l$ é único. Mostre a coincidência numérica como verificação. A comparação com conteúdo é plena × reduzida.
Ruído de medição é necessário. Sem ele, observador mais rápido sempre ganha e "justificar os polos do observador" fica vazio. Com ruído de encoder, a reduzida repassa $y$ sem filtro para $\hat x$ e a plena filtra. Faça uma varredura do fator $\alpha$ (polos do observador / polos de malha fechada) mostrando erro de estimação × desempenho em MF.
Com $y=x$ a observabilidade do balanço é fraca. O zero em $\pm j\sqrt{g/l_0}$ está quase em cima do par de polos, o que se vê na sua FT. Calcule $\mathrm{cond}(\mathcal O)$ e o gramiano. Se ficar ruim, mencione medir também $\theta$ (inclinômetro) como alternativa, mas mantenha o SISO como no T1.
Se $T$ variar com $l$ (Lyapunov com gain scheduling), aparece um termo $\dot T x$ que não está no modelo do erro. Para $\dot l$ pequeno ele é desprezível; para Luenberger agendado não há esse problema.
Escolha $l$ e $F$ de modo que $T$ seja bem condicionado. 6. O que faltou no plano
Requisitos quantificados (hoje só estão como placeholder): $|\theta|\le0{,}1$ rad, erro de rastreio menor que a margem, balanço residual após a parada, tempo de acomodação, esforço máximo, folga mínima aos obstáculos.
Métricas automáticas: RMSE, $\max|\theta|$, folga mínima com sinal, $\max|u|$, $\int u^2$, erro de estimação.
Dois sentidos de "malha aberta". No item 2 do T2 é a resposta da planta a condições iniciais e a degrau. No item 3(c) é só $u_{ff}$ aplicado ao não linear, a ser comparado com MF sem e com observador.
Validação do simulador não linear antes de tudo. Energia constante com $D=0,f=0$; concordância das formas escalar e matricial (a $\mathbf C$ vem de \cite{Almutairi}); erro linear × NL decaindo com a amplitude. Isso já serve ao item 2(b).
Perturbações e incertezas: ruído, erro inicial de estimação ($\hat x(0)\neq x(0)$), e $m_{real}\in\{0{,}5;1;2\}\,m$. Isso evidencia o benefício do integrador.
Saturação e anti-windup (se você tiver os limites de força reais).
Diagrama de blocos da simulação (exigido) em TikZ: gerador de trajetória, controlador, observador, planta não linear.
Organização: um script por etapa, CSVs decimados para 500–1000 pontos, e métricas exportadas em .tex para \input, evitando transcrição manual.
Resposta analítica do item 2(a): como você já tem $V$ e $\Lambda$, a solução modal sai em forma fechada (rampa + exponencial + senoide amortecida), para comparar com simulação.
Controlabilidade e observabilidade: o sistema deve sair completamente controlável e observável para todo $l>0$, então a decomposição de Kalman fica trivial. Faltam os postos e os condicionamentos. 7. Roteiro proposto
Parâmetros, simulador NL e validação.
T2.2 (malha aberta): condições iniciais, degrau (em $l$, em torno de $f_l=-mg$), analítico × LTI × NL, varredura de amplitude, controlabilidade e observabilidade.
Cenário, planejador, trajetória, requisitos.
Controladores A/B/C(/D) e decisão LTI × scheduling.
Observadores e varredura de $\alpha$.
Rodadas comparativas e exportação.
Texto. 8. Achados nos arquivos
No T1, $D_x,D_y,D_l$ aparecem como amortecimento e também como matriz de transmissão direta ($y_x=\mathbf C_x\mathbf x_x+D_xf_x$). É um conflito de notação; renomeie a direta (por exemplo, $\mathbf E$).
Não encontrei no main.tex a definição explícita do problema de controle, que o enunciado do T1 pede. Ela entra agora na seção de projeto.
O resumo fala em "seis graus de liberdade", mas $\mathbf q$ tem 5. A tabela diz "Massa da carga $X$". Isso entra na reescrita da introdução e do resumo.
Premissas

Se você não tiver os dados reais, adotarei estas: área de trabalho de cerca de $2\times1{,}5$ m, $l\in[0{,}1;1{,}0]$ m, duas caixas, $|\theta|\le 0{,}1$ rad no cenário nominal, sem saturação (reportando o pico de força) e ruído de encoder de $\sigma\approx0{,}5$ mm. Posso adotá-las, ou você tem a área e os limites de força reais do laboratório?

vamos migrar para python então, vamos fazer Duas caixas, uma baixa e uma alta e inflar os obstáculos. quero mover x e y juntos e mover l separado. Estou em dúvida entre o trapézicom com quíntico de jerk mínimo ou o polinômio de 7o grau (o segundo caso também seria a partir do trapézio? torna o seguimento mais complicado? me explique melhor ). qual a expressão de u\_{ff}? Quero usar gain scheduling em tudo. Quero apenas uma abordagem para Observador, acho que vou querer comparar abordagens de controlador. Vou usar RMSE para as métricas. não entendi 'Dois sentidos de "malha aberta".' acho que não estou lembrando direito sobre feedfoward. Dado o tamanho do trabalho não quero perturbações, incertezas ou ruido. quero saturação e anti-windup

as informações que tenho sobre a plataforma real que estou me baseando:
"
O sistema é composto por quatro subsistemas principais: base estrutural fixa, ponte
(bridge), carro (trolley) e mecanismo de içamento (hoist), conforme destacado na Fi-
gura 6. A ponte desloca-se no eixo X, o carro movimenta-se no eixo Y e o içamento
ocorre no eixo Z por meio de cabo e polia. As principais dimensões são apresentadas na
Tabela 2.
Tabela 2 – Dimensões da estrutura mecânica da plataforma.
Parâmetro
Dimensões externas da base (C × L × A)
Seção dos perfis de alumínio
Dimensões da ponte (eixo X)
Dimensões do carro (eixo Y)
Fonte: O autor.
4.1.2
Valor
1660 × 1160 × 1160 mm3
80 × 80 mm2
340 × 1160 mm2
340 × 340 mm2
Movimentação da ponte — Eixo X
A ponte móvel desloca-se sobre trilhos laterais fixados na estrutura base. Cada ex-
tremidade da área de deslocamento da ponte possui eixos rígidos apoiados por mancais,
sendo as duas extremidades mecanicamente interligadas por duas correntes sincronizadas.
Esta configuração evita o desalinhamento da ponte durante o movimento, fenômeno co-
nhecido como efeito de racking, que poderia comprometer a precisão do posicionamento.
O sistema de transmissão por corrente foi selecionado por proporcionar maior ro-
bustez em comparação com alternativas como correias sincronizadas. O acionamento é
realizado de forma indireta: uma engrenagem está acoplada ao eixo rígido de uma das
extremidades da ponte, enquanto outra engrenagem de mesmo diâmetro está fixada ao
eixo do motor. A transmissão de movimento do motor para o eixo rígido é realizado por
meio de uma corrente.
As dimensões da ponte móvel, que se desloca ao longo do eixo X, são de 340 ×
1160 mm2 . Na Figura 8, são apresentadas a configuração da ponte móvel e a estrutura do
sistema de acionamento do eixo X.
4.1.3
Movimentação do carro — Eixo Y
O carro desloca-se sobre trilhos instalados na ponte móvel, adotando um princípio
de funcionamento análogo ao do eixo X. Em função das menores dimensões desse sub-
sistema, os eixos nas extremidades são interligados por meio de uma única corrente de
comando. O sistema de acionamento, por sua vez, está conectado diretamente a um dos
eixos localizados ao longo do curso de deslocamento do carro.
O carro possui dimensões de 340 × 340 mm2 . A geometria da ponte forma uma
estrutura em camadas, que garante elevada rigidez estrutural e a estabilidade do carromesmo sob carga vertical elevada. Na Figura 9, são ilustrados a ponte móvel com o carro
e a estrutura do sistema de acionamento do eixo Y .
4.1.4
Mecanismo de içamento — Eixo Z
O mecanismo de içamento é responsável pela movimentação vertical da carga sus-
pensa. O tracionamento do cabo é realizado por meio de um motor acoplado ao eixo de
um carretel de enrolamento. Após o carretel, há uma polia posicionada em um eixo rí-
gido, apoiado em mancais, responsável pelo alinhamento e orientação do cabo, evitando
o contato com a estrutura e garantindo o correto enrolamento no carretel. O deslocamento62
angular desse eixo é utilizado pelo sistema de sensoriamento para a determinação da mo-
vimentação do cabo. Na Figura 10, apresenta-se uma vista explodida do mecanismo de
içamento."

Respondo na ordem das dúvidas e fecho com as decisões atualizadas. Ainda não executei nada.

1. Qual perfil de trajetória

O trapézio não é base para o polinômio de grau 7. São formas alternativas da mesma função de tempo $s(\tau)$, $\tau=t/T$, que vai de 0 a 1. Cada junta de um segmento segue $q_i(t)=q_{i,0}+\Delta_i\,s(\tau)$, com a mesma duração $T$ para $x$ e $y$. Assim o movimento conjunto de $x$ e $y$ sai como uma reta no plano.

Perfil Aceleração Jerk Pico $v$ Pico $a$
Trapézio (1/3–1/3–1/3) degraus impulsos $1{,}5\,\Delta/T$ $4{,}5\,\Delta/T^2$
Quíntico contínua salta nas pontas $1{,}875\,\Delta/T$ $5{,}77\,\Delta/T^2$
Grau 7 contínua contínuo $2{,}19\,\Delta/T$ $7{,}5\,\Delta/T^2$

O grau 7 tem $v=a=\dddot s=0$ nas pontas: $s(\tau)=35\tau^4-84\tau^5+70\tau^6-20\tau^7$.

Corrijo o que eu disse antes. O feedforward exato (seção 2) usa a 4ª derivada de $p$. No quíntico o jerk salta nas pontas, então $p^{(4)}$ tem um impulso e o $u_{ff}$ também. O grau 7 deixa $p^{(4)}$ limitado, e o $u_{ff}$ só dá saltos finitos nas pontas. As "trapezoidais suavizadas" (S-curve) têm o mesmo problema do quíntico. Eu fico com o grau 7.

Ele não complica o seguimento. $s$ e suas 4 derivadas são polinômios em forma fechada, cinco linhas de código. O preço é um pico de aceleração maior para o mesmo $T$, que se compensa alongando $T$.

2. Expressão de $u_{ff}$

No modelo linear, $p=x+l\theta_x$ (posição da carga) é saída plana, com $l$ constante durante os segmentos de $x,y$:

$$\theta_r=-\frac{\ddot p}{g},\qquad x_r=p+\frac{l}{g}\ddot p$$

Da primeira linha de $\mathbf A_x$, $M_x\ddot x - mg\theta + D_x\dot x = f_x$, resulta

$$u_{ff,x}=M_x\ddot x_r+D_x\dot x_r-mg\,\theta_r=(M_x+m)\ddot p+D_x\dot p+\frac{l}{g}\left(M_x\,p^{(4)}+D_x\,\dddot p\right)$$

Para $y$ vale o mesmo com $M_y,D_y$. A referência de estados é $\mathbf x_{ref}=[\dot x_r,\ \dot\theta_r,\ x_r,\ \theta_r]^T$, com $\dot x_r=\dot p+\tfrac{l}{g}\dddot p$ e $\dot\theta_r=-\dddot p/g$.

Para o içamento, usando o sinal do seu modelo, $(M_l+m)\ddot l+D_l\dot l-mg=f_l$:

$$u_{ff,l}=(M_l+m)\ddot l_r+D_l\dot l_r-mg$$

O $-mg$ é a compensação de gravidade. Como você move $l$ separado de $x,y$, a hipótese de $l$ constante vale exatamente nos segmentos de $x,y$.

3. "Dois sentidos de malha aberta" e feedforward

Feedforward é a parte do esforço calculada só a partir da referência, sem usar medidas. É a resposta à pergunta "que força eu precisaria se o modelo fosse perfeito?". O feedback corrige o desvio. O $p\,r$ de $u=pr-Kx$ é o feedforward mais simples, um ganho estático.

Malha aberta, nesse enunciado, aparece em dois lugares com sentidos diferentes:

Item 2 do T2 (análise em malha aberta) é o estudo da planta sozinha. Solta-se com $\theta_0\neq0$ e $u=0$, ou aplica-se um degrau, e compara-se a solução analítica com a simulação LTI e a não linear. Não envolve trajetória nem controlador.
Item 3(c) é uma estratégia de controle: aplicar só $u=u_{ff}(t)$ à planta não linear, sem realimentar nada. Ela é comparada com a malha fechada sem e com observador.

Os controladores ficam assim em termos de feedforward e feedback:

A: feedforward estático $p\,r$ mais feedback.
B: sem feedforward; o integrador faz o trabalho.
C: feedforward dinâmico ($u_{ff}$ e $\mathbf x_{ref}$) mais feedback e integrador.
A malha aberta é só o termo $u_{ff}$ do C.

Vale esperar: sem perturbações, a malha aberta deve ir razoavelmente bem no cenário nominal. Ela deve falhar no cenário de estresse, onde o não linear se afasta do modelo.

4. Decisões registradas e implicações
   Gain scheduling: só se aplica a $x$ e $y$. O subsistema $L$ não depende de $l$, então seus ganhos são fixos. O parâmetro de agendamento é o $l$ medido. Para $x,y$ agendo $K(l)$, $k_a(l)$, $p(l)$ e $L(l)$ com os mesmos polos de malha fechada em toda a faixa de $l$, calculados numa grade fina e interpolados.
   Observador único: recomendo Luenberger com $L(l)$. O erro $\dot e=(A(l)-L(l)C)e$ continua exato no sentido quasi-LPV. Nos de Lyapunov, $T(l)$ variante cria um termo $\dot T x$ que não está no modelo.
   Sem perturbações, incertezas ou ruído: concordo. Uma sugestão que não é perturbação: iniciar com um balanço pequeno, por exemplo $\theta_0=3^\circ$, desconhecido pelo observador ($\hat{\mathbf x}(0)=$ repouso). Sem isso o erro de estimação começa em zero e a convergência do observador não aparece.
   Saturação: o observador deve receber $\mathrm{sat}(u)$, o esforço realmente aplicado. Os limites serão definidos a partir do pico de $u_{ff}$ do nominal, para o nominal não saturar e o estresse saturar. Se você tiver o torque ou a força real dos motores, uso esses valores.
   Anti-windup: back-calculation, $\dot x_a=(r-y)+\tfrac{k_{aw}}{k_a}\left(\mathrm{sat}(u)-u\right)$, com $k_{aw}$ da ordem da banda de malha fechada. Sendo contínuo, é mais amigável ao integrador numérico que o clamping.
   RMSE: o RMSE sozinho esconde picos. Sugiro acrescentar na mesma tabela $\max|\theta|$, folga mínima aos obstáculos e $\max|u|$, que custam uma linha cada. Para o RMSE eu calcularia o erro da junta ($x-x_{ref}$) e o erro da posição real da carga em relação ao caminho planejado, que é o que importa para colisão.
5. Plataforma e cenário

Pelas suas dimensões (base $1660\times1160\times1160$ mm, perfis de 80 mm, ponte de 340 mm, carro de $340\times340$ mm), estimo o curso útil em $x\approx1{,}1$ m, $y\approx0{,}6$ m e altura útil de cerca de 1 m, o que bate com $l\in[0{,}1;1{,}0]$ m. É uma estimativa: não sei onde ficam os batentes.

Como $y$ é estreito, a caixa alta deve ser fina e ficar junto a uma parede, deixando um corredor de contorno. A caixa baixa fica no caminho para exigir içamento. Os segmentos serão de dois tipos, só $l$ ou só $(x,y)$ em linha reta, e o planejador funde movimentos consecutivos de $x$ e $y$ em diagonal quando livres. Parametrizo tudo no código e te mostro a figura antes de seguir.

Plano atualizado
Parâmetros, simulador não linear e validação.
T2.2: malha aberta da planta (analítico × LTI × NL), controlabilidade e observabilidade.
Cenário, planejador, trajetória de grau 7 e $u_{ff}$.
Controladores A/B/C (D opcional) com scheduling, saturação e anti-windup.
Observador de Luenberger com $L(l)$, com o balanço inicial desconhecido.
Comparação: malha aberta × MF com estados × MF com observador, e exportação.

Para o passo 3, você confirma o curso de $x\approx1{,}1$ m e $y\approx0{,}6$ m, ou tem os valores reais dos batentes? Estando de acordo, começo pelo simulador e pelo item 2 (malha aberta).

vamos implementar trapézio, quíntico e grau 7 e dependendo dos resultados vou escolher 1, vamos fazer a escada:

$u=-Kx+k_a x_a$, com $\dot x_a=r-y$.
adicionar referência de estados da trajetória, $u=u_{ff}-K(x-x_{ref})+k_a x_a$.
adionar mais um integrador para usar integrador duplo.

que tu sugeriu e talvez eu deixe alguma de fora pro relatório não ficar muito extenso. Vamos usar "malha aberta" extritamente como "$\theta_0\neq0$ e $u=0$, ou aplica-se um degrau". Ok vamos usar rmse, max \theta e max erros x y e l, quero desenhar esses erros na legenda do plot e não queria muitos (por ex o plot de x vai receber rmse, max err x e max err theta, esse último vai ser igual pra cada subsistema em cada teste mas tudo bem)

vamos usar x = 1m, y = 0.5 e l \in [0.1;1.0]m, não achei os valores de saturação, vamos inventar mesmo

mas alguma coisa para planejar antes disso? quando estivermos prontos vamos partir para refazer o que já está feito em python e tudo que dá para implementar nas simulações sem controle, a parte em malha aberta n linear e qlpv, os obstáculos, as trajetórias etc (quero fazer tudo analiticamente antes da implementação e decidir contigo os parâmetros de controle como autovalores etc, a cada passo ir testando até achar um resultado bom antes de continuar)

Antes de codar, ficam fechar alguns detalhes da escada e da matriz de testes, as decisões que ainda estão abertas e a lista do que derivar à mão primeiro.

1. Escada e matriz de testes
   B: $u=-Kx+k_ax_a$, com $r$ igual ao caminho planejado.
   C: B mais feedforward, $u=u_{ff}-K(x-x_{ref})+k_ax_a$.
   D: B com $x_{a2}$ (integrador duplo), sem feedforward. Assim B → D e B → C são duas formas de zerar o erro em rampa, e D é a candidata a ficar de fora do relatório.

O C exige derivadas de $p$ até a 4ª, então só roda com quíntico e grau 7. No trapézio a aceleração salta, $x_r=p+\tfrac{l}{g}\ddot p$ ganha degraus e o $u_{ff}$ ganha impulsos. B e D rodam com os três perfis.

Para a matriz não explodir, faço em duas fases. A fase 1 compara os perfis com o controlador B, por métricas analíticas e por simulação. A fase 2 fixa o perfil escolhido e compara a escada. Se o trapézio vencer a fase 1, o C não terá como entrar, e isso vira um argumento de projeto no texto.

Chamo o $u_{ff}$ sem realimentação de "feedforward puro", sem usar "malha aberta". É um diagnóstico gratuito (basta $K=0$, $k_a=0$ no C) e você decide se mostra.

Para comparar malha aberta e malha fechada sem perder o sentido estrito de malha aberta, sugiro um teste de regulação: $\theta_0\neq0$ e $r$ constante, em três versões: $u=0$, MF com estados e MF com observador. É o mesmo teste da análise em malha aberta, e a comparação sai direta.

2. Decisões abertas (com default proposto)
   Item Default proposto
   Trapézio simétrico, com fração de aceleração $\beta=1/3$ ($v_{max}=1{,}5\Delta/T$, $a_{max}=4{,}5\Delta/T^2$)
   Métrica de erro em $x,y$, erro da carga: $(x+l\sin\theta_x\cos\theta_y)-p_{d,x}$ (idem em $y$); em $l$, $l-l_d$
   Legendas plot de $x$: RMSE, $\max|e_x|$, $\max|\theta_x|$; plot de $y$: idem com $\theta_y$; plot de $l$: RMSE e $\max|e_l|$
   Janela de RMSE do início até 3 s após a parada, para o balanço residual contar
   Duração $T$ pelo maior entre limites de $v$, $a$ e $\theta$ por eixo
   Estresse mesmo caminho com $T\to\lambda T$ ($\lambda<1$), até $\theta$ chegar a ~10–15°
   Saturação $\pm$ ~1,3× o pico de $u_{ff}$ nominal (ordem de 1,5–2 kN, pois $F\approx Dv$ domina)
   Polos de MF mesma estrutura em todo $l$ (a definir no passo de controle)

Sobre o erro da carga: o erro da junta penalizaria o C por seguir $x_r=p+l\ddot p/g$, que difere de $p$ de propósito. Para colisão importa a carga. $\max|\theta|$ não é erro, é o ângulo absoluto, que é o que valida a linearização.

3. Folha analítica antes do código
   Simulador NL: forma de 1ª ordem $\dot{\mathbf x}=[\ddot{\mathbf q};\dot{\mathbf q}]$ com $\mathbf M(\mathbf q)^{-1}$. Teste analítico de $\mathbf C$: $\dot{\mathbf M}-2\mathbf C$ antissimétrica e $\dot E=\dot{\mathbf q}^T(\mathbf f-\mathbf D\dot{\mathbf q})$.
   Malha aberta:
   Resposta analítica: a solução modal, rampa mais exponencial mais senoide amortecida, que sai direto dos seus $\mathbf V,\boldsymbol\Lambda$.
   Testes: $\theta_0\in\{5^\circ,30^\circ\}$ com $u=0$ em $l\in\{0{,}2;0{,}55;0{,}9\}$; degrau em $f_x$, $f_y$ e $\delta f_l$ (em torno de $-mg$); e um degrau de içamento durante um balanço, para o qLPV divergir do LTI.
   Previsão do erro LTI×NL: na oscilação livre, $\omega\approx\omega_0(1-\theta_0^2/16)$. Com $\theta_0=0{,}1$ rad, $\omega_0\approx4{,}2$ e $t=30$ s, a defasagem já é de ~0,08 rad. O erro cresce com $\theta_0^3$.
   Previsão do erro qLPV×NL: o qLPV descarta o termo $2\dot l\dot\theta$ de $l\ddot\theta+2\dot l\dot\theta+\ddot x+g\theta=0$. Em variação lenta de $l$, a amplitude real cresce como $l^{-3/4}$ ao encurtar o cabo, e a do qLPV decresce como $l^{1/4}$. É o argumento analítico para mover $l$ separado e devagar.
   Perfis: fórmulas $s,\dot s,\dots,s^{(4)}$ e constantes de pico dos três. Quíntico: $5{,}77\,\Delta/T^2$. Grau 7: $s=35\tau^4-84\tau^5+70\tau^6-20\tau^7$, com $\dot s=140\tau^3(1-\tau)^3$, pico de velocidade $2{,}19\,\Delta/T$ e de aceleração $7{,}5\,\Delta/T^2$ (corrigi o valor do quíntico para jerk que dava na tabela anterior; os picos de $v$ e $a$ estão certos).
   Previsão de balanço residual por perfil: $\Theta_{res}=\tfrac{\omega_0}{g}\left|\int_0^T\ddot p\,e^{j\omega_0t}dt\right|$. Dá para comparar os três perfis e escolher $T$ sem simular. No trapézio, se $\beta T=k\,T_p$, o resíduo se anula. Dá um experimento barato: trapézio sintonizado × não sintonizado.
   Caminho: a geometria do cenário, a inflação e as regras de fusão dos segmentos. Proposta inicial (ajustamos olhando a figura): chão em $z=-1{,}0$, caixa baixa com topo em $z\approx-0{,}75$ no meio do percurso (exige $l$ menor), caixa alta fina encostada em $y=0$ com topo em $z\approx-0{,}2$ (obriga a contornar por $y$).
   Esforços: picos de $v$, $a$ e $u_{ff}$ por eixo, para fixar saturações e $\theta_{max}$ do cenário.

No passo de controle entram o agendamento $K(l)$, $k_a(l)$, $L(l)$, a escolha dos autovalores e o anti-windup do integrador duplo. Nesse último, back-calculation numa só entrada não basta, porque o windup se propaga de $x_{a1}$ para $x_{a2}$, e vamos ter que desenhar a lei.

4. Critérios de aceite por etapa

Cada etapa só libera a seguinte quando passar:

G1: deriva de energia < $10^{-6}$ relativo; $\dot{\mathbf M}-2\mathbf C$ antissimétrica na precisão de máquina; $\theta\to0$ reproduz o LTI.
G2: analítico = LTI numérico (~$10^{-8}$); qLPV com $l$ constante = LTI em $l$; o erro vs NL cai com a amplitude como previsto.
G3: caminho sem colisão no mapa inflado; $v,a,|\theta_{ref}|$ dentro dos limites; $\Theta_{res}$ pequeno.
G4: projeto de controle, a combinar passo a passo quando chegarmos lá. 5. Código

Um pacote enxuto: params.py, nl_model.py, lti_models.py, profiles.py, planner.py, controllers.py, observer.py, scenarios.py, export.py. Cada etapa sai com um script próprio que gera CSV e .tex (obstáculos e métricas) em python/out/, no mesmo estilo do ../octave/lugar_das_raizes.csv.

Próximo passo

Começo pelos itens 1 e 2 da folha analítica (simulador NL e malha aberta), com as expressões em forma fechada antes de qualquer código. Fechamos os defaults da seção 2 ou você quer mudar algum antes de eu começar?

pera, o que precisamos decidir? gostei de "feedforward puro", sobre o código, quero usar arquivos de configuração yaml para os parâmetros

Para começar a etapa 1 (simulador NL e malha aberta) você não precisa decidir nada além da estrutura dos YAMLs. Das decisões que listei, a maioria só trava mais adiante. Fica assim:

Decisão Quando trava Default
Casos de teste da malha aberta ($\theta_0$, $l$, amplitude dos degraus, duração) agora $\theta_0\in\{5^\circ,30^\circ\}$, $l\in\{0{,}2;0{,}55;0{,}9\}$ m, degrau de 100 N em $f_x,f_y$ e de $\pm$20 N em $\delta f_l$, 30 s
Geometria do cenário (caixas, raio da carga, margens) etapa 3 a proposta da mensagem anterior; ajustamos olhando a figura
Limites de $v$, $a$, $\theta_{max}$ e regra de $T$ por segmento etapa 3 os da folha analítica
Fração de aceleração $\beta$ do trapézio etapa 3 $1/3$
Definição do erro da carga e janela do RMSE etapa 3 erro da posição da carga; 3 s após a parada
Cenário de estresse ($\lambda$) etapa 3 $\lambda$ ajustado até $\theta\approx10$–$15^\circ$
Polos de malha fechada, polos do observador, saturações, anti-windup etapa 4 em diante decidimos juntos, testando

A rigor, só o primeiro item pertence ao agora, e já tem default.

YAML

Proponho um arquivo por assunto, em python/config/, para trocar cenário ou polos sem mexer no resto:

plant.yaml: parâmetros físicos, $g$, faixa de $l$, $l_0$
open_loop.yaml: casos de teste da malha aberta
scenario.yaml: área de trabalho, caixas, margens de inflação, início e fim
trajectory.yaml: perfis, limites, $\beta$, regra de $T$, $\lambda$ do estresse
control.yaml: polos, grade de agendamento, saturações, anti-windup, observador
sim.yaml: passo, tempo final, janela do RMSE, decimação dos CSVs

Convenções: SI em tudo, ângulos em graus nos YAMLs (sufixo \_deg, convertido ao ler), e nenhum número mágico nos .py. O carregador valida chaves obrigatórias e faixas físicas. Cada saída (CSV e .tex) é gravada com o hash do YAML que a gerou, para você saber de qual configuração veio cada figura.

Exemplo de plant.yaml:

yaml
masses: # kg
Mx: 148.16
My: 154.05
Ml: 134.08
m: 5.82
damping: # N·s/m
Dx: 2475.66
Dy: 4000.00
Dl: 2913.24
gravity: 9.81 # m/s^2
cable: # m
l_min: 0.1
l_max: 1.0
l0: 0.55

E de open_loop.yaml:

yaml
free_response:
theta0_deg: [5, 30]
l: [0.2, 0.55, 0.9]
step_response:
fx: 100.0 # N
fy: 100.0 # N
dfl: [20.0, -20.0] # N, em torno de f_l = -m g
horizon: 30.0 # s

Seguimos com essa divisão em seis arquivos e começo pelo simulador e pela malha aberta?

Geometria do cenário: raio da carga de 0.04m e o resto deixo vc escolher e mudo se preferir
vamos usar o default para o resto

ok pode gerar os códigos, quero usar uv como gerenciador, use tb pathlib Path

Vou montar o projeto Python (config YAML, simulador não linear, modelos LTI/qLPV, malha aberta, cenário, planejador e trajetórias), rodar os testes e conferir os números contra o T1.

Pasted text.txt
ponte_rolante_python.zip

continuei a conversa em outra instância do claude, deixei a conversa e os arquivos de código em anexo se não conseguir ler o zip me avise antes de continuar, caso contrário leia tudo e continue de onde parou

Vou abrir o zip e ler o projeto inteiro antes de responder à sua pergunta sobre os polos.

Consegui ler o zip, o main.tex e a conversa do outro chat. Ainda não alterei o projeto: tudo abaixo vem de um script de exploração separado (alocação por Ackermann com K(l) agendado, simulado no modelo não linear). O zip está sem o patch do PBH, então não dependo dele.

Polos usados (receita do outro chat)

Mantêm-se o polo do atrito, o par pendular com ζ = 0,5 em ω₀(l) = √(g(M+m)/(M l)), e um polo duplo em −ωp (posição e integrador), com ωp = 3. Reproduzi o RMSE do B (76/57 mm contra 76/59 mm), então a interpretação bate.

eixo l (m) ω₀ atrito par pendular (ζ = 0,5) posição + integrador
x 0,10 10,10 −16,54 −5,05 ± 8,74j −3 (duplo)
x 0,55 4,305 −16,67 −2,15 ± 3,73j −3 (duplo)
x 1,00 3,193 −16,69 −1,60 ± 2,77j −3 (duplo)
y 0,10 / 0,55 / 1,00 10,09 / 4,302 / 3,191 −25,84 / −25,94 / −25,95 os mesmos pares de x −3 (duplo)
l qualquer (sem balanço) −20,82 (não há par) −3 (duplo)

Para ζ = 0,7 em l = 0,55 o par vira −3,01 ± 3,07j. Em x com l₀, K = [4865, 1839, 22152, −4654] e kₐ = 2,31·10⁴.

Polos só reais, e quão grandes

É possível. Como os subsistemas são controláveis, qualquer conjunto de polos reais simétricos pode ser alocado. Testei ζ = 1 (polo duplo em −ω₀) e ζ = 1,5 (−1,6 e −11,3).

Regulação com θ₀ = 3° nos dois eixos e referência parada. Em malha aberta o balanço leva mais de 15 s para cair a 0,3°.

ζ (ωp = 3) acomodação a 0,3° força máx. fx / fy
0,2 3,7 s 88 / 141 N
0,5 1,8 s 200 / 284 N
0,7 1,2 s 281 / 376 N
1,0 (reais) 1,2 s 414 / 516 N
ωp (ζ = 0,7) acomodação força máx. fx / fy θ máx.
1,5 1,2 s 512 / 773 N 3,0°
3 1,2 s 281 / 376 N 3,0°
6 1,1 s 808 / 1518 N 3,4°
10 1,0 s 3561 / 6103 N 4,8°

Polos reais funcionam, mas custam mais força e mais atraso no seguimento (RMSE do B sobe de 76 para 91 mm de ζ = 0,5 para 1). ζ = 0,7 já leva o balanço a zero com menos esforço. Quanto ao tamanho, a força de fy dobra a cada passo de ωp acima de 3 e θ passa a crescer. Por isso eu não passaria de ωp ≈ 6, e perto do atrito (−16,7 em x) os ganhos explodem.

Erro constante em rampa

Para o B, com y = x e numerador sem termo em s, o erro em rampa de velocidade v é

$$e_{ss}=v\,\tau,\qquad \tau=-\sum_i \mathrm{Re}\!\left(\frac{1}{p_i}\right)=\frac{1}{|p_f|}+\frac{2\zeta}{\omega_0}+\frac{2}{\omega_p}.$$

Com ωp = 3 e ζ = 0,5, τ = 0,96 s: 240 mm a 0,25 m/s. Mesmo com ωp → ∞ sobram τ ≥ 0,06 + 2ζ/ω₀ = 0,29 s (ζ = 0,5) ou 0,385 s (ζ = 0,7). O B nunca chega perto de 20 mm; o D zera por construção, e o C também. Seu requisito serve, portanto, para separar as estruturas, não para sintonizar o B.

Desempenho no não linear (grau 7)
caso RMSE x / y / l (mm) erro máx. x / y (mm) θ máx. força máx. fx / fy / fl (N)
nominal, B (ωp = 3) 76 / 57 / 28 217 / 164 1,0° 508 / 604 / 388
nominal, B (ωp = 6) 54 / 41 / 16 158 / 123 1,2° 551 / 672 / 451
nominal, C (qualquer polo) ≈ 0 ≈ 0 1,2° 551 / 676 / 488
estresse, FF puro 4,6 / 6,7 / 0,5 9 / 13 11,9° 2357 / 3448 / 1461
estresse, C (ωp = 3) 1,7 / 1,7 / 0,1 5 / 5 12,1° 2379 / 3449 / 1461
estresse, B (ωp = 3) 168 / 116 / 54 414 / 275 4,0° 949 / 776 / 575

No nominal, sem perturbação, o C dá o mesmo resultado para qualquer polo. Os polos só pesam na regulação e no estresse. No estresse, o balanço residual cai de 0,88° (FF puro) para 0,10° (C).

Duas correções ao que veio do outro chat
Força que cresce com ωp no B. Em parte era artefato. Com o integrador zerado na partida, o B tem picos de 3,7 kN em fy e 16 kN em fl, e θ de 23°. Com o integrador pré-carregado para u = 0 no início (xₐ(0) = K₃x(0)/kₐ), o pico cai para 0,6 kN. O aumento de força com ωp que aparece acima é o da regulação, que é real.
Estresse e requisito de θ. O estresse atual mira 12° e o seu requisito é θ ≤ 10°. Sugiro mudar stress.target_theta_deg de 12.0 para 9.0 em config/trajectory.yaml.
Observador 5× mais rápido

Para ωp = 3 e ζ = 0,5, os polos do observador de x ficam em −83,4, −10,8 ± 18,6j e −15. O ganho é L = [2,1·10³; 1,3·10⁶; 1,0·10²; 1,8·10⁵], com |L| = 1,3·10⁶ (fator 2: 1,5·10⁴). Cada milímetro de erro em x corrige cerca de 1300 rad/s² em θ̈. Sem ruído não há problema de estimação, mas ainda não simulei o observador, então o pico transitório é um ponto de atenção.

Proposta

Fixar ζ = 0,7, ωp = 3 (duplo, em x, y e l) e o requisito de rampa ≤ 20 mm a 0,25 m/s, com θ ≤ 10° e erro da carga ≤ 20 mm. Depois entram o integrador duplo (D), a saturação com anti-windup e o observador. Se aceitar, os limites que eu testaria são de uns 1,5 kN em x, 2 kN em y e 0,8 kN em l (o nominal não satura e o estresse satura).

Você aceita ζ = 0,7, ωp = 3 e esse requisito de rampa?

vamos usar ζ = 0,7 e ωp = 3, então

Fechado: ζ = 0,7 e ωp = 3 em x, y e l. Agora levo isso para o projeto como módulo de controle. Entram os controladores B, C e D (integrador duplo) com K(l) agendado, mais o teste de erro em rampa, a regulação com θ₀ e o nominal/estresse no modelo não linear. Saturação, anti-windup e observador ficam para o passo seguinte, para testarmos um de cada vez.

Antes do script, confiro se a alocação acerta os polos (inclusive o polo triplo do D) e se o erro de rampa bate com a fórmula.

Com ζ = 0,7 e ωp = 3 fixados, os controladores B, C e D estão implementados com K(l) agendado e simulados no modelo não linear. Os 24 testes passam, os antigos e os novos. Os estados são medidos, sem observador, saturação ou anti-windup ainda.

O que copiar para o projeto

Quatro arquivos novos, nos mesmos caminhos relativos de python/: config/control.yaml, src/crane/control.py, scripts/05_controle.py e tests/test_control.py. Há uma edição em arquivo existente: em config/trajectory.yaml, troque target_theta_deg: 12.0 por 9.0. O run_all.py já pega o 05 pelo glob (o script leva cerca de 1 min). No README, acrescente a linha | 05_controle | B, C, D com K(l) agendado no NL: rampa, nominal, estresse, regulação | e troque "Ainda não há controladores" por "Ainda não há observador".

Os polos desejados, as variáveis de estado e o ganho de cada subsistema seguem a receita acordada. O integrador começa pré-carregado para u = 0 na partida (no D só o segundo integrador). Com o estresse em 9°, o λ ficou em 0,366 (5,9 s), e o θ de referência chega a 9° dentro do seu limite de 10°.

Erro constante em rampa (LTI fechado, l₀)
eixo v (m/s) τ (s) B D
x 0,25 1,052 263 mm 0
y 0,25 1,031 258 mm 0
l 0,15 0,715 107 mm 0

A simulação bate com $e_{ss}=v\tau$ até a quarta casa. O B reprova o requisito de 20 mm e o D passa por construção.

Trajetória no modelo não linear (grau 7)
cenário caso RMSE x / y / l (mm) erro máx. x / y / l (mm) θ máx. x / y balanço residual força máx. fx / fy / fl (N)
nominal FF puro 0 / 0 / 0 0 / 0 / 0 1,2° / 1,2° 0,00° 551 / 676 / 488
nominal B 82 / 62 / 28 233 / 174 / 84 0,9° / 0,8° 0,21° 490 / 576 / 388
nominal C 0 / 0 / 0 0 / 0 / 0 1,2° / 1,2° 0,00° 551 / 676 / 488
nominal D 48 / 38 / 15 116 / 100 / 40 2,0° / 2,0° 0,58° 733 / 906 / 565
estresse FF puro 2,4 / 2,3 / 0,4 4 / 4 / 1 8,7° / 9,1° 0,30° 1467 / 2235 / 1262
estresse B 165 / 114 / 50 402 / 271 / 138 3,0° / 2,3° 1,40° 776 / 738 / 561
estresse C 0,6 / 0,5 / 0,0 2 / 2 / 0 8,8° / 9,0° 0,02° 1473 / 2235 / 1262
estresse D 98 / 103 / 36 327 / 252 / 104 7,4° / 5,6° 3,38° 1112 / 1408 / 1056

Regulação com θ₀ = 3° em x e y e referência parada (|θ| < 0,3°):

caso tempo de acomodação força máx. fx / fy
malha aberta não chega em 15 s 0
B 1,2 s 281 / 376 N
D 1,9 s 537 / 985 N
O que isso diz
O D não atende o erro da carga. Ele zera o erro de rampa, mas uma trajetória de grau 7 tem velocidade e aceleração variáveis. Em ωp = 8 o D ainda erra 54 mm no nominal, e no estresse com ωp ≥ 5 passa de 10° em θ (13,5° com ωp = 8). Só o C atende os dois requisitos (θ ≤ 10° e erro da carga ≤ 20 mm).
O feedforward puro já atende os requisitos de posição, porque o modelo é bom e não há perturbações. O valor da realimentação aparece na regulação (de mais de 15 s para 1,2 s) e no balanço residual do estresse (de 0,30° para 0,02°, com o erro caindo de 2,4 para 0,6 mm).
O D no artigo. Eu o manteria numa linha de tabela para mostrar que atender o requisito de rampa não basta, e cortaria se faltar espaço.
Saturação (próximo passo)

Com o estresse em 9°, os picos do C caíram para 1,47 / 2,24 / 1,26 kN, então os limites que sugeri antes (1,5 / 2 / 0,8 kN) já não saturariam x no estresse. Proponho ±1,0 kN em x, ±1,5 kN em y e ±0,8 kN em l: o nominal (0,55 / 0,68 / 0,49 kN) não satura e o estresse satura nos três eixos. O anti-windup será por back-calculation, e no D será preciso tratar os dois integradores.

Você aceita esses limites de saturação?

Control
Code
·PY
05 controle
Code
·PY
Control
Code
·YAML
Test control
Code
·PY
