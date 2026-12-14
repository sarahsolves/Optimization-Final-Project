function [x, fx, neval] = firefly(f, xmin, xmax, tamanhoPopulacao, alpha, gamma, beta0, maxGeracoes, sentido)
% MÉTODO FIREFLY 
%
%(✿◠‿◠)(✿◠‿◠)(✿◠‿◠) BATISTA, SARAH PEREIRA (✿◠‿◠)(✿◠‿◠)(✿◠‿◠)
%
% Entradas:
%   f                - funcao objetivo
%   xmin, xmax       - limites inferiores e superiores das variaveis
%   tamanhoPopulacao - numero de vagalumes
%   alpha            - intensidade da perturbacao aleatoria
%   gamma            - coeficiente de absorcao da luz
%   beta0            - atratividade para distancia zero
%   maxGeracoes      - numero maximo de geracoes
%   sentido          - 'min' para minimizar ou 'max' para maximizar
%
% Saidas:
%   x       - melhor ponto encontrado
%   fx      - valor da funcao nesse ponto
%   neval   - numero de avaliacoes da funcao objetivo

    tic; % Inicia a contagem do tempo

    % AQUI COMEÇA O ALGORITMO FIREFLY

    xmin = xmin(:);
    xmax = xmax(:);

    n = numel(xmin);
    populacao = xmin' + rand(tamanhoPopulacao, n) .* (xmax - xmin)';
    valores = avaliarPopulacao(populacao, f);
    neval = tamanhoPopulacao;

    if strcmpi(sentido, 'min')
        [melhorValor, indiceMelhor] = min(valores);
    else
        [melhorValor, indiceMelhor] = max(valores);
    end
    
    melhorPonto = populacao(indiceMelhor, :)';
    historico = zeros(maxGeracoes + 1, n + 2);
    historico(1, :) = [0, melhorPonto', melhorValor];

    for geracao = 1:maxGeracoes
        
        % As intensidades sao calculadas
        valoresGeracao = valores;

        for i = 1:tamanhoPopulacao
            for j = 1:tamanhoPopulacao
                if i == j || ~maisBrilhante(valoresGeracao(j), valoresGeracao(i), sentido)
                    continue;
                end

                distancia = norm(populacao(i, :) - populacao(j, :));
                beta = beta0 * exp(-gamma * distancia^2);
                xNovo = populacao(i, :)' + beta * ...
                    (populacao(j, :)' - populacao(i, :)') + ...
                    alpha * (rand(n, 1) - 0.5);

                % Mantem o novo vagalume dentro dos limites do domínio.
                xNovo = max(xmin, min(xmax, xNovo));
                populacao(i, :) = xNovo';
                valorNovo = avaliarPonto(f, xNovo);
                neval = neval + 1;
                valores(i) = valorNovo;

                if maisBrilhante(valorNovo, melhorValor, sentido)
                    melhorValor = valorNovo;
                    melhorPonto = xNovo;
                end
            end
        end

        historico(geracao + 1, :) = [geracao, melhorPonto', melhorValor];
    end

    x = melhorPonto;
    fx = melhorValor;
    
    fprintf('\n Histórico de execução:\n');
    disp(historico);
    
    
    % tempo de execução

    tempo_execucao = toc; 

    fprintf('Tempo de execução do Firefly: %.2f segundos\n', tempo_execucao);
    fprintf('Tempo de execução: %.2f minutos\n', tempo_execucao/60);
    
    valores = avaliarPopulacao(populacao, f);
    fprintf('Mínimo inicial: %.12g\n', min(valores));
    fprintf('Máximo inicial: %.12g\n', max(valores));
    fprintf('Valores distintos: %d\n', numel(unique(valores)));

    %% Gráfico de convergência: melhor valor de f por iteração
    ftrajeto = historico(:, end);

    figure;
    plot(0:maxGeracoes, ftrajeto, '-o', ...
        'Color', 'm', 'MarkerFaceColor', 'm', ...
        'LineWidth', 1.5, 'MarkerSize', 4);
    xlabel('Geração');
    ylabel('Melhor valor de f(x)');
    title('Convergência do algoritmo Firefly');
    legend('Melhor valor', 'Location', 'best');
    grid on;
    
end

% Funções auxiliares 

function valores = avaliarPopulacao(populacao, f)

    valores = zeros(size(populacao, 1), 1);
    
    for i = 1:size(populacao, 1)
        valores(i) = avaliarPonto(f, populacao(i, :)');
    end
    
end

function valor = avaliarPonto(f, x)

    valor = f(x);

end

function resultado = maisBrilhante(valor1, valor2, sentido)
    if strcmpi(sentido, 'min')
        resultado = valor1 < valor2;
    else
        resultado = valor1 > valor2;
    end
end
