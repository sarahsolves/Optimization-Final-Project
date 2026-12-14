function mse = objetivoMSE(E, eps_exp, sigma_exp, strain, groupid)

    % microplast 3.2
    [sigma_num] = microplast(50,'CR100T3',10,'periodic',strain, E, groupid);

    % Extrai os dados da curva do eixo atual
    hp = findall(gcf, 'Type', 'line');

    eps_num = get(hp(4), 'XData');
    sigma_num = get(hp(4), 'YData');

    eps_num = abs(eps_num(:));
    sigma_num = abs(sigma_num(:));

    [eps_num, ordem] = sort(eps_num);
    sigma_num = sigma_num(ordem);

    sigma_pred = interp1(eps_num, sigma_num, eps_exp, 'linear');
    mse = mean((sigma_pred - sigma_exp).^2);
end