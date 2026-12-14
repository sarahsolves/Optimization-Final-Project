function [x, fx, neval] = algoritmo_genetico(f, xmin, xmax, tamanhoPopulacao, maxGeracoes, probMutacao, nBits)
% ALGORITMO GENETICO - MAXIMIZAÇÃO DE FUNÇÃO EM UM DOMÍNIO
% PARA USAR COMO MINIMIZAÇÃO, TROQUE O SINAL DA FUNÇÃO E SEJA FELIZ
%
%(✿◠‿◠)(✿◠‿◠)(✿◠‿◠) BATISTA, SARAH PEREIRA (✿◠‿◠)(✿◠‿◠)(✿◠‿◠)
%
% Entradas:
%   f                 - funcao objetivo, chamada como f(x), com x vetor coluna
%   xmin, xmax        - vetores dos limites inferiores e superiores do domínio
%   tamanhoPopulacao  - número de individuos (deve ser par)
%   maxGeracoes       - numero maximo de geracoes
%   probMutacao       - probabilidade de mutacao por bit
%   nBits             - bits usados para cada variavel
%
% Saidas:
%   x          - melhor ponto encontrado
%   fx         - valor de f(x)
%   neval      - número de avaliações da função durante a avaliação 
%                das populações.

    tic; % Inicia a contagem do tempo

    xmin = xmin(:);
    xmax = xmax(:);

    n = numel(xmin);
    numeroBits = n * nBits;
    pontoCruzamento = randi([1, numeroBits - 1]);
    
    %% População inicial aleatória
    
    % Gera um cromossomo com as variaveis em binario tudo junto
    % Por exemplo 2 variáveis e 3 bits por variável pode ser [ 001 010 ] 
    % para o primeiro indivíduo 
    populacao = randi([0 1], tamanhoPopulacao, numeroBits);

    melhorValor = -inf;
    melhorIndividuo = populacao(1, :);
    historico = zeros(maxGeracoes + 1, n + 2);
    
    neval = 0;

    %% LOOP DAS GERAÇÕES
    for geracao = 0:maxGeracoes
        
        % Chama a função que calcula aptição
        valores = avaliarPopulacao(populacao, f, xmin, xmax, nBits);
        
        neval = neval + numel(valores);
        
        [melhorDaGeracao, indiceMelhor] = max(valores);

        if melhorDaGeracao > melhorValor
            melhorValor = melhorDaGeracao;
            melhorIndividuo = populacao(indiceMelhor, :);
        end
        
        % Chama a função pra decodificar o melhor indivíduo
        xMelhor = decodificar(melhorIndividuo, xmin, xmax, nBits);
        historico(geracao + 1, :) = [geracao, xMelhor', melhorValor];
        
        if geracao == maxGeracoes
            break;
        end
        
        % Chama a função pra seleção
        pais = selecionarRoleta(populacao, valores);
        
        % Chama a função pra cruzamento
        descendentes = cruzarUmPonto(pais, pontoCruzamento);
        
        % Chama a função pra mutação
        descendentes = mutarBits(descendentes, probMutacao);

        populacao = descendentes;
        
    end
    
    % tempo de execução

    tempo_execucao = toc;
    
    fprintf('Tempo de execução do SA: %.2f segundos\n', tempo_execucao);
    fprintf('Tempo de execução: %.2f minutos\n', tempo_execucao/60);

    x = decodificar(melhorIndividuo, xmin, xmax, nBits);
    fx = f(x);
    
    %% GRÁFICOS E IMPRESSÕES 
    
    fprintf('Historico: [geracao, x1, ..., x%d, f(x)]\n', n);
    disp(historico);

    figure;
    plot(historico(:,1), historico(:,end), 'm-', 'LineWidth', 2);
    xlabel('Geração');
    ylabel('Melhor valor de f(x)');
    title('Convergência do Algoritmo Genético');
    legend('Melhor valor');
    grid on;
    hold off;

end

%%BLOCO DE FUNÇÕES AUXILIARES (❁´◡`❁)(❁´◡`❁)(❁´◡`❁)(❁´◡`❁)(❁´◡`❁)

%% AVALIAÇÃO DA POPULAÇÃO (FITNESS/APTIDÃO)

function valores = avaliarPopulacao(populacao, f, xmin, xmax, nBits)

    tamanhoPopulacao = size(populacao, 1);
    
    % Cria um espaço para guardar uma aptidão por indivíduo
    valores = zeros(tamanhoPopulacao, 1);

    for i = 1:tamanhoPopulacao
        x = decodificar(populacao(i, :), xmin, xmax, nBits);
        valor = f(x);

        valores(i) = valor;
    end
end

%% DECODIFICAÇÃO DE BINÁRIO PARA DECIMAL 

function x = decodificar(individuo, xmin, xmax, nBits)
    n = numel(xmin);
    x = zeros(n, 1);
    maiorInteiro = 2^nBits - 1;

    for j = 1:n 
        
        % Cria um intervalo de tamanho nBits para o bloco de cada variável j
        indices = (j - 1) * nBits + (1:nBits);
        
        % Extrai do cromossomo o bloco de bits que representa a variável j
        bits = individuo(indices);
        
        % Cria um bloco com 2^n 2^n-1 e por aí vai
        pesos = 2 .^ ((nBits - 1):-1:0);
        
        %Calculo o valor x correspondente ao binário 
        valorInteiro = sum(double(bits) .* pesos);
        
        % Coloca o valor dentro dos limites do intervalo definido
        x(j) = xmin(j) + valorInteiro * (xmax(j) - xmin(j)) / maiorInteiro;
    
    end
end

%% SELEÇÃO DOS PAIS PARA CRUZAMENTO (SORTEIO DA ROLETA)

function pais = selecionarRoleta(populacao, valores)

    pesos = valores;
    
    % Desloca os valores quando são negativos ou zero
    if any(pesos <= 0)
        pesos = pesos - min(pesos) + eps;
    end
    
    % Calcula as probabilidades
    probabilidades = pesos / sum(pesos);
    
    % Soma as probabilidades progressivamente 
    acumuladas = cumsum(probabilidades);
    
    % Cria um espaço para guardar os pais
    pais = zeros(size(populacao));

    for i = 1:size(populacao, 1)
        
        sorteio = rand;
        
        % Encontra o primeiro intervalo que o sorteio se encontra
        indice = find(sorteio <= acumuladas, 1, 'first');
        if isempty(indice)
            indice = numel(valores);
        end
        pais(i, :) = populacao(indice, :);
    end
    
end

%% CRUZAMENTO

function descendentes = cruzarUmPonto(pais, ponto)
    
    descendentes = pais;
    
    % Número de bits é do tamanho das colunas dos pais, só pra garantir
    % que tem bits suficientes pra cruzamento
    nBitsIndividuo = size(pais, 2);
    if nBitsIndividuo < 2
        return;
    end
    
    % Garante que o ponto de corte fica em algum lugar no meio do
    % cromossomo
    ponto = min(ponto, nBitsIndividuo - 1);

    % Cruza os pais dois a dois (1 com 2, 3 com 4 e assim vai)
    for i = 1:2:size(pais, 1)
        pai1 = pais(i, :);
        pai2 = pais(i + 1, :);
        descendentes(i, :) = [pai1(1:ponto), pai2(ponto + 1:end)];
        descendentes(i + 1, :) = [pai2(1:ponto), pai1(ponto + 1:end)];
    end
end

%% MUTAÇÃO

function descendentes = mutarBits(descendentes, probMutacao)

    % Matriz que sorteia se vai mutar um bit ou não
    % Quando vc sorteia um numero menor que probMutacao,
    % mascara retorna true (1)
    mascara = rand(size(descendentes)) < probMutacao;
    
    % Faz a troca quando mascara for true (1)
    descendentes(mascara) = 1 - descendentes(mascara);
    
end
