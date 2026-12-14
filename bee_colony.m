function [x, fx, trial, trajeto, ftrajeto] = bee_colony(sn, f, xmin, xmax, dim, itermax)
% COLÔNIA ARTIFICIAL DE ABELHAS (ABC) 
%
%(✿◠‿◠)(✿◠‿◠)(✿◠‿◠) BATISTA, SARAH PEREIRA (✿◠‿◠)(✿◠‿◠)(✿◠‿◠)
%
% Entradas:
%   sn      - numero total de abelhas (deve ser par)
%   f       - funcao objetivo
%   xmin    - limite inferior do dominio (EM VETOR LINHA)
%   xmax    - limite superior do dominio
%   dim     - numero de variaveis
%   limit   - tentativas sem melhora antes de abandonar uma fonte
%   itermax - numero maximo de iteracoes

    tic; % Inicia a contagem do tempo
    
    xmin = xmin(:)';
    xmax = xmax(:)';

    % numero de fontes de alimento
    bn = sn / 2;  
    
    % tentativas sem melhora antes de abandonar uma fonte
    limit = (sn * dim) / 2;

    % Inicializa as fontes aleatoriamente dentro dos limites.
    fontes = xmin + rand(bn, dim) .* (xmax - xmin);
    
    fprintf('\nFontes iniciais:\n');
    disp(fontes);

    valores = zeros(bn, 1);
    fit = zeros(bn, 1);
    trial = zeros(bn, 1);
    neval = 0;

    % Avalia as fontes iniciais
    for i = 1:bn
        valores(i) = f(fontes(i, :));

        neval = neval + 1;
        
        fit(i) = calcular_fitness(valores(i));
                 
    end
    
    fprintf('\nFx inicial:\n');
    disp(valores);

    fprintf('\nFit inicial:\n');
    disp(fit);

    % Melhor solucao encontrada até agora
    [fx, indice] = min(valores);
    x = fontes(indice, :);
    
    % Guarda o melhor ponto inicial e o melhor ponto de cada iteração
    trajeto = zeros(itermax + 1, dim);
    trajeto(1, :) = x;
    ftrajeto = zeros(itermax + 1, 1);
    ftrajeto(1) = fx;

    iter = 0;

    while iter < itermax

        % Fase campeira
        for i = 1:bn
            [v, fv, fitv] = gerar_vizinho(fontes, i, f, xmin, xmax);

            neval = neval + 1;
            
            if fitv > fit(i)
                fontes(i, :) = v;
                valores(i) = fv;
                fit(i) = fitv;
                trial(i) = 0;
            else
                trial(i) = trial(i) + 1;
            end

            if valores(i) < fx
                fx = valores(i);
                x = fontes(i, :);
            end
        end

        % Fase seguidora
        probabilidades = fit / sum(fit);

        for abelha = 1:bn
            i = escolher_fonte(probabilidades);

            [v, fv, fitv] = gerar_vizinho(fontes, i, f, xmin, xmax);

            neval = neval + 1;
            
            if fitv > fit(i)
                fontes(i, :) = v;
                valores(i) = fv;
                neval = neval + 1;
                fit(i) = fitv;
                trial(i) = 0;
            else
                trial(i) = trial(i) + 1;
            end

            if valores(i) < fx
                fx = valores(i);
                x = fontes(i, :);
            end
        end

        % Fase exploradora
        for i = 1:bn
            if trial(i) >= limit
                fontes(i, :) = xmin + rand(1, dim) .* (xmax - xmin);
                valores(i) = f(fontes(i, :));
                fit(i) = calcular_fitness(valores(i));
                trial(i) = 0;

                if valores(i) < fx
                    fx = valores(i);
                    x = fontes(i, :);
                end
            end
        end

        iter = iter + 1;
        trajeto(iter + 1, :) = x;
        ftrajeto(iter + 1) = fx;
        
    end
    
    % tempo de execução

    tempo_execucao = toc;
    
    fprintf('Tempo de execução do Firefly: %.2f segundos\n', tempo_execucao);
    fprintf('Tempo de execução: %.2f minutos\n', tempo_execucao/60);
    
    fprintf('\nAvaliações da função:\n');
    disp(neval);
    
    fprintf('\nNúmero de iterações:\n');
    disp(iter);
   
    %% Gráfico de convergência: melhor valor de f por iteração
    
    figure;
    plot(0:itermax, ftrajeto, '-o', ...
        'Color', 'm', 'MarkerFaceColor', 'm', ...
        'LineWidth', 1.5, 'MarkerSize', 2);
    xlabel('Iteração');
    ylabel('Melhor valor de f(x)');
    title('Convergência da Colônia Artificial de Abelhas');
    legend('Melhor valor');
    grid on;

end

function fit = calcular_fitness(valor)
    if valor >= 0
        fit = 1 / (1 + valor);
    else
        fit = 1 + abs(valor);
    end
end


function [v, fv, fitv] = gerar_vizinho(fontes, i, f, xmin, xmax)
    bn = size(fontes, 1);
    dim = size(fontes, 2);

    % Escolhe uma fonte vizinha diferente da fonte i.
    k = randi(bn);
    while k == i
        k = randi(bn);
    end

    % Modifica uma coordenada.
    j = randi(dim);
    phi = -1 + 2 * rand();

    v = fontes(i, :);
    v(j) = fontes(i, j) + phi * (fontes(i, j) - fontes(k, j));

    % Mantem a solucao dentro dos limites.
    v = min(max(v, xmin), xmax);

    fv = f(v);
    fitv = calcular_fitness(fv);
end


function indice = escolher_fonte(probabilidades)
    sorteio = rand();
    acumulada = cumsum(probabilidades);

    indice = find(sorteio <= acumulada, 1, 'first');

    if isempty(indice)
        indice = numel(probabilidades);
    end
end