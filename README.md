# Algoritmos de Otimização em MATLAB

Este repositório contém a implementação dos métodos clássicos: Powell, BFGS e Newton, os quais realizam busca unidimensional através do método da Seção Áurea. Ademais, estão implementados os algoritmos heurísticos 
e metaheurísticos: Algoritmo Genético, Recozimento Simulado, Colônia de Vagalumes e Colônia de Abelhas.
Estão presentes aqui o código que calcula o gradiente e a hessiana, bem como o código com a função objetivo aproximada.

## Uso

Para rodar os algoritmos, instale o MATLAB, insira os dados de entrada e rode os códigos.

```matlab
% Exemplo

% Insira os dados de entrada
strain = [-0.002;0.0004;0];
dados = readmatrix('dados_exp.xlsx');
eps_exp  = dados(:,1);
sigma_exp = dados(:,2);
xL = [10000; 5000; 25000];
xU = [30000; 15000; 35000];
groupid = [1; 2; 3];

% Defina a função objetivo (Apenas pra demonstração pois este código chama uma função
% sob direitos autorais)
f = @(E)objetivoMSE(E,eps_exp,sigma_exp,strain,groupid);

% Carregue os dados da função aproximada
load('dados_treino_MSE.mat', 'Etrain.mat', 'Jtrain.mat', 'coef.mat', 'xL.mat', 'xU.mat');

% Defina uma função objetivo aproximada 
f_aprox = @(E) surrogateMSE(E, xL, xU, coef);

% Defina os dados iniciais
x0 = [11500; 5750; 30000];

% Defina as restrições
g = @(x) [xmin(:) - x(:);   	          % xmin - x <= 0
          x(:) - xmax(:)];   	          % x - xmax <= 0

h = @(x) [];

% Rode a otimização

% Exemplo de um método randômico
rng(semente)                  % Defina uma semente (opcional)
[x, fx, neval] = firefly(f, xmin, xmax, tamanhoPopulacao, alpha, gamma, beta0, maxGeracoes, sentido)

% Exemplo de um método clássico com MFPE
solverOpts = struct( ...
    'itermax', 100, ...
    'tolAlpha', 1e-6, ...
    'tolCP', 1e-6);

minimizar = @(phi, xAtual, op) powell_golden( ...
    phi, xAtual, op.itermax, op.tolAlpha, op.tolCP);

opts = struct( ...
    'rp0', 1, ...
    'gamma', 5, ...
    'nit', 20, ...
    'tol', 1e-6, ...
    'solverOptions', solverOpts);

[x, fmin, info] = mfpe(f_aprox, g, h, x0, minimizar, opts)


