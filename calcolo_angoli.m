function [angoli] = calcolo_angoli(segmento_prox, segmento_dist)
    % Funzione per calcolare gli angoli articolari tra due segmenti scheletrici
    % Input:
    %   segmento_prox - matrice Nx9 rappresentante le matrici di rotazione del segmento prossimale
    %   segmento_dist - matrice Nx9 rappresentante le matrici di rotazione del segmento distale
    % Output:
    %   angoli - matrice Nx3 contenente gli angoli di abduzione/adduzione, flessione/estensione e rotazione interna/esterna

    nFrames = size(segmento_prox, 1);

    % Inizializzazione della matrice di output
    angoli = NaN(nFrames, 3);

    % Ciclo sui frame
    for iFrame = 1:nFrames
        % Creazione delle matrici di rotazione per il segmento prossimale e distale
        R_prox = [segmento_prox(iFrame, 1:3)', segmento_prox(iFrame, 4:6)', segmento_prox(iFrame, 7:9)'];
        R_dist = [segmento_dist(iFrame, 1:3)', segmento_dist(iFrame, 4:6)', segmento_dist(iFrame, 7:9)'];

        % Verifica la presenza di NaN nelle matrici di rotazione
        if any(isnan(R_prox(:))) || any(isnan(R_dist(:)))
            continue; % Salta questo frame se ci sono NaN nei dati
        end

        % Calcolo della matrice di rotazione relativa
        R_relative = R_prox' * R_dist;

        % Calcolo degli angoli articolari (convenzione YXZ)
        add_abd = atan2d(-R_relative(3, 2), R_relative(3, 3)); % Rotazione interna/esterna
        flex_est = atan2d(R_relative(3, 1), sqrt(R_relative(1, 1)^2 + R_relative(2, 1)^2)); % Abduzione/adduzione
        intra_extra = atan2d(-R_relative(2, 1), R_relative(1, 1)); % Flessione/estensione

        % Salvataggio degli angoli nella matrice di output
        angoli(iFrame, :) = [add_abd, flex_est, intra_extra];
    end
end