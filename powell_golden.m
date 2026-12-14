function [x, fx, neval, trajeto, k] = powell_golden(f, x0, itermax, tolAlpha, tolCP)
% MÉTODO DE POWELL
% COM BUSCA UNIDIMENSIONAL POR SEÇÃO ÁUREA
%
%(✿◠‿◠)(✿◠‿◠)(✿◠‿◠) BATISTA, SARAH PEREIRA (✿◠‿◠)(✿◠‿◠)(✿◠‿◠)
%

    n = numel(x0);
    U = eye(n);

    % Inicializa o ponto
    x = x0;
    fx = f(x);
    neval = 1;
    k=0;
    
    %Pra fazer gráfico
    trajeto = x(:).';
    
    ftrajeto = fx;

    for k = 1:itermax
        
        % Guarda o início deste ciclo para calcular o deslocamento.
        xInicio = x;

        % Busca em cada direção.
        for i = 1:n
            d = U(:, i);

            [alpha, nBusca] = buscaPowell(f, x, d, tolAlpha);
            neval = neval + nBusca;

            x = x + alpha*d;
            
        end

        % Deslocamento feito neste ciclo.
        dNova = x - xInicio;

        if norm(dNova) > eps
            % Descarta a primeira direção e acrescenta a nova.
            U = [U(:, 2:n), dNova];

            % Busca na nova direção, partindo do ponto corrente.
            [alpha, nBusca] = buscaPowell(f, x, dNova, tolAlpha);
            neval = neval + nBusca;

            x = x + alpha*dNova;
            
        end

        % Avalia e conta a função no ponto final do ciclo.
        fx = f(x);
        neval = neval + 1;
        
        %Pra fazer gráfico
        trajeto(end+1,:) = x(:).';
        
        ftrajeto(end+1) = fx;

        % Compara o fim deste ciclo com o começo do mesmo ciclo.
        if norm(x - xInicio) < tolCP
            break;
        end
             
    end
    
 %% Imprimir resultados

if n == 2
    fprintf('Ciclo       x1          x2          f(x)\n');

    for q = 1:size(trajeto, 1)
        fprintf('%5d   %10.5f  %10.5f  %12.6g\n', ...
            q-1, trajeto(q,1), trajeto(q,2), ftrajeto(q));
    end

    fprintf('Ciclo       x1          x2          x3          f(x)\n');

    for q = 1:size(trajeto, 1)
        fprintf('%5d   %10.5f  %10.5f  %10.5f  %12.6g\n', ...
            q-1, trajeto(q,1), trajeto(q,2), trajeto(q,3), ftrajeto(q));
    end
elseif n == 3
    fprintf('Ciclo       x1          x2          x3          f(x)\n');

    for q = 1:size(trajeto, 1)
        fprintf('%5d   %10.5f  %10.5f  %10.5f  %12.6g\n', ...
            q-1, trajeto(q,1), trajeto(q,2), trajeto(q,3), ftrajeto(q));
    end
end
    
%% Gráfico

if n == 2
    % Gráfico de curvas de nível para duas variáveis
    amplitude1 = max(trajeto(:,1)) - min(trajeto(:,1));
    amplitude2 = max(trajeto(:,2)) - min(trajeto(:,2));
    margem = 0.15 * max([amplitude1, amplitude2, 1]);

    x1 = linspace(min(trajeto(:,1))-margem, ...
                  max(trajeto(:,1))+margem, 200);
    x2 = linspace(min(trajeto(:,2))-margem, ...
                  max(trajeto(:,2))+margem, 200);

    [X1, X2] = meshgrid(x1, x2);
    Z = zeros(size(X1));

    for q = 1:numel(X1)
        Z(q) = f([X1(q); X2(q)]);
    end

    figure;
    contour(X1, X2, Z, 30);
    hold on;

    plot(trajeto(:,1), trajeto(:,2), '-o', ...
        'Color', 'm', 'MarkerFaceColor', 'm', ...
        'LineWidth', 1.5, 'MarkerSize', 5);

    plot(x0(1), x0(2), 'ks', ...
        'MarkerFaceColor', 'k', 'MarkerSize', 9);

    plot(x(1), x(2), 'bp', ...
        'MarkerFaceColor', 'b', 'MarkerSize', 12);

    xlabel('x_1');
    ylabel('x_2');
    title('Método de Powell com Seção Áurea');
    legend('Curvas de nível', 'Evolução da solução', ...
        'Ponto inicial', 'Ponto final', 'Location', 'best');
    grid on;
    axis equal;
    hold off;

elseif n == 3
    % Gráfico para funções de 3 variáveis
    if numel(x0) == 3
        margem = 15000;			
			
        xmin = min(trajeto(:,1)) - margem;			
        xmax = max(trajeto(:,1)) + margem;			
        ymin = min(trajeto(:,2)) - margem;			
        ymax = max(trajeto(:,2)) + margem;			

        [X1, X2] = meshgrid(linspace(xmin, xmax, 100), ...
                    linspace(ymin, ymax, 100));

        x3_fixo = 0;
        Z = zeros(size(X1));

        for k = 1:numel(X1)
            Z(k) = f([X1(k); X2(k); x3_fixo]);
        end

        figure;
        contour(X1, X2, Z, 30);
        hold on;

        plot(trajeto(:,1), trajeto(:,2), '-o', ...
            'Color', 'm', 'MarkerFaceColor', 'm', ...
            'LineWidth', 1.5, 'MarkerSize', 5);

        plot(trajeto(1,1), trajeto(1,2), 'ks', ...
            'MarkerFaceColor', 'k', 'MarkerSize', 9);

        plot(x(1), x(2), 'bp', ...
            'MarkerFaceColor', 'b', 'MarkerSize', 12);

        grid on;
        axis equal;
        xlabel('x_1');
        ylabel('x_2');
        title('Powell com Seção Áurea para f(x_1, x_2, 0)');
        legend('Curvas de nível', 'Evolução do mínimo', ...
            'Ponto inicial', 'Ponto final', ...
            'Location', 'best');
        hold off;
    end  
end

end


function [alpha, neval] = buscaPowell(f, x, d, tolAlpha)
% Encontra um intervalo que contém o mínimo ao longo de d
% e aplica a seção áurea nesse intervalo.

    % Problema unidimensional: phi(t) = f(x + t*d).
    phi = @(t) f(x + t*d);

    passo = 1;

    % Avalia no ponto atual e a um passo em cada sentido.
    f0 = phi(0);
    fMais = phi(passo);
    fMenos = phi(-passo);
    neval = 3;

    if fMais >= f0 && fMenos >= f0
        % O valor aumenta nos dois sentidos: o mínimo está
        % entre -passo e passo.
        a = -passo;
        b = passo;

    else
        % Escolhe o sentido em que f diminui.
        if fMais < fMenos
            sentido = 1;
            fAtual = fMais;
        else
            sentido = -1;
            fAtual = fMenos;
        end

        anterior = 0;
        atual = sentido*passo;
        encontrouIntervalo = false;

        % Amplia o passo até f parar de diminuir.
        for j = 1:60
            proximo = 2*atual;
            fProximo = phi(proximo);
            neval = neval + 1;

            if fProximo >= fAtual
                % O mínimo está entre anterior e proximo.
                a = min(anterior, proximo);
                b = max(anterior, proximo);
                encontrouIntervalo = true;
                break;
            end

            anterior = atual;
            atual = proximo;
            fAtual = fProximo;
        end

        if ~encontrouIntervalo
            error(['Não foi possível encontrar um intervalo ', ...
                   'para a seção áurea após 60 expansões.']);
        end
    end

    % Minimiza phi no intervalo encontrado.
    [alpha, ~, nGolden] = golden_section(a, b, tolAlpha, phi);
    neval = neval + nGolden;
end