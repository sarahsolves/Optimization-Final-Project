function [x, fmin, info] = mfpe(f, g, h, x0, minimizar, opts)
% MFPE MÉTODO DA FUNÇÃO DE PENALIDADE EXTERIOR
%
% USO:
%   [x,fmin,info] = mfpe(f,g,h,x0,minimizar,opts)
%
% Entradas:
%   f         funcao objetivo escalar f(x)
%   g         funcao que retorna g(x)<=0 (use @(x)[] se nao houver)
%   h         funcao que retorna h(x)=0  (use @(x)[] se nao houver)
%   x0        ponto inicial, vetor coluna ou linha
%   minimizar funcao auxiliar com interface
%             xNovo = minimizar(phi,xAtual,opcoesSolver)
%   opts      rp0, gamma, nit, tol, tolRestricao, tolX,
%             solverOptions e mostrarIteracoes (opcional)
%
% A funcao auxiliar pode chamar qualquer solver irrestrito existente sem
% alterar o codigo dele. Ela recebe phi como objetivo irrestrito e xAtual
% como ponto inicial daquela rodada.
%
% MFPE usa phi(x,rp)=f(x)+rp*(sum(max(0,g(x)).^2)+sum(h(x).^2)).
% rp inicia pequeno e cresce por rp <- gamma*rp.

    tic; % Inicia a contagem do tempo

    rp0 = obterOpcao(opts, 'rp0', 1);
    gamma = obterOpcao(opts, 'gamma', 3);
    nit = obterOpcao(opts, 'nit', 20);
    tol = obterOpcao(opts, 'tol', 1e-6);
    tolRestricao = obterOpcao(opts, 'tolRestricao', tol);
    tolX = obterOpcao(opts, 'tolX', tol);
    solverOptions = obterOpcao(opts, 'solverOptions', struct());
    mostrarIteracoes = obterOpcao(opts, 'mostrarIteracoes', true);

    x = x0(:);
    rp = rp0;
    phiAnterior = avaliarPhi(f, g, h, x, rp);
    xAnterior = x;

    % Historico inclui a estimativa inicial e cada minimizacao irrestrita.
    
    historicoX = x.';
    historicoF = f(x);
    historicoPhi = phiAnterior;
    historicoRp = rp;
    historicoViolacao = violacaoRestricoes(g, h, x);
    convergiu = false;
    criterio = 'numero maximo de rodadas';

for k = 1:nit
    % Funcao pseudo-objetivo desta rodada de penalidade.
    phi = @(x) avaliarPhi(f, g, h, x, rp);

    % Chama o metodo irrestrito selecionado pelo usuario.
    xAnterior = x;
    x = minimizar(phi, x, solverOptions);
    x = x(:);

    phiAtual = avaliarPhi(f, g, h, x, rp);
    violacao = violacaoRestricoes(g, h, x);
    deltaPhi = abs(phiAtual - phiAnterior);
    deltaX = norm(x - xAnterior);

    historicoX(end+1,:) = x.'; %#ok<AGROW>
    historicoF(end+1,1) = f(x); %#ok<AGROW>
    historicoPhi(end+1,1) = phiAtual; %#ok<AGROW>
    historicoRp(end+1,1) = rp; %#ok<AGROW>
    historicoViolacao(end+1,1) = violacao; %#ok<AGROW>

    if mostrarIteracoes
        fprintf(['MFPE rodada %2d | rp = %.4g | f(x) = %.8g | ', ...
            'phi = %.8g | violacao = %.3g | ||dx|| = %.3g\n'], ...
            k, rp, f(x), phiAtual, violacao, deltaX);
    end

    % Alem do criterio de variacao de phi do pseudocodigo, exige-se que
    % as restricoes estejam satisfeitas e que x tenha estabilizado.
    if deltaPhi < tol && violacao < tolRestricao && deltaX < tolX
        convergiu = true;
        criterio = 'variacao de phi, viabilidade e variacao de x';
        break;
    end

    % Guarda phiAtual antes de aumentar rp
    phiAnterior = phiAtual;
    rp = rp * gamma;

end

    fmin = f(x); % valor do objetivo original, sem penalidade
    info.x = x;
    info.fmin = fmin;
    info.iteracoes = size(historicoX, 1) - 1;
    info.convergiu = convergiu;
    info.criterio = criterio;
    info.rhoFinal = historicoRp(end);
    info.violacaoFinal = historicoViolacao(end);
    info.historicoX = historicoX;
    info.historicoF = historicoF;
    info.historicoPhi = historicoPhi;
    info.historicoRho = historicoRp;
    info.historicoViolacao = historicoViolacao;

    % tempo de execução

    tempo_execucao = toc;
    
    fprintf('Tempo de execução: %.2f segundos\n', tempo_execucao);
    fprintf('Tempo de execução: %.2f minutos\n', tempo_execucao/60);
    
    melhorF = cummin(historicoF);

    % gráfico de convergência
    figure;
    plot(0:numel(melhorF)-1, melhorF, '-o', ...
        'Color', 'm', 'MarkerFaceColor', 'm', ...
        'LineWidth', 1.5, 'MarkerSize', 4);
    xlabel('Iteração do MFPE');
    ylabel('Melhor valor de f(x)');
    title('Convergência do MFPE');
    legend('Melhor valor encontrado', 'Location', 'best');
    grid on;
    
end

function valor = avaliarPhi(f, g, h, x, rp)
gv = g(x);
hv = h(x);
valor = f(x) + rp * (sum(max(0, gv(:)).^2) + sum(hv(:).^2));
end

function violacao = violacaoRestricoes(g, h, x)
gv = g(x);
hv = h(x);
violacao = max([0; max(0, gv(:)); abs(hv(:))]);
end

function valor = obterOpcao(opts, nome, padrao)
if isfield(opts, nome)
    valor = opts.(nome);
else
    valor = padrao;
end
end
