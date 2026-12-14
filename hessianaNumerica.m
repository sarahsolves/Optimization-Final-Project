% Função pra calcular hessiana da função pseudo-objetivo
function H = hessianaNumerica(fun, x)
    x = x(:);
    n = numel(x);
    H = zeros(n, n);

    for j = 1:n
        passo = 1e-4 * max(1, abs(x(j)));
        e = zeros(n, 1);
        e(j) = passo;

        H(:, j) = (gradienteNumerico(fun, x + e) ...
                 - gradienteNumerico(fun, x - e)) / (2 * passo);
    end

    H = (H + H.') / 2;
end