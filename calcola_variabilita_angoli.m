function [media_values, dev_std_values, cv_values] = calcola_variabilita_angoli(data)
    % Funzione per calcolare l'andamento medio, la deviazione standard e la variabilità
    % per ogni campo di una struttura
    % Input:
    %   data - struttura contenente i dati per i quali calcolare le statistiche
    % 
    % Output:
    %   Media, deviazione standard e coefficiente di variazione per ciascun campo della struttura

    media_values = struct();
    dev_std_values = struct();
    cv_values = struct();

    % Ottieni i nomi dei campi della struttura
    fields = fieldnames(data);

    % Calcolo delle statistiche per ogni campo
    for i = 1:numel(fields)
        field = fields{i};
        values = data.(field);
        
        % Calcolo della media, deviazione standard e coefficiente di variazione
        media_values.(field) = mean(values);
        dev_std_values.(field) = std(values);
        if media_values.(field) ~= 0
            cv_values.(field) = (dev_std_values.(field) / media_values.(field)) * 100;
        else
            cv_values.(field) = 0;
        end
        
        % Imposta a 0 se CV è NaN o Inf
        if isnan(cv_values.(field)) || isinf(cv_values.(field))
            cv_values.(field) = 0;
        end
    end
end