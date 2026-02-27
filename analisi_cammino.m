function output = analisi_cammino(cicli_passi, tempi_appoggio_tallone, traj)
    % Analisi delle caratteristiche del cammino con gestione dinamica dei cicli
    
    % Separazione cicli destri e sinistri
    num_cicli = size(cicli_passi, 1);
    
    % Inizializzazione vettori
    lunghezza_passo_destro = [];
    lunghezza_passo_sinistro = [];
    tempi_appoggio_destro = [];
    tempi_appoggio_sinistro = [];
    
    % Calcolo lunghezza passi e tempi di appoggio
    for i = 1:num_cicli
        % Alterna calcoli tra destro e sinistro
        if mod(i, 2) == 1  % Ciclo destro
            if cicli_passi(i, 2) <= size(traj.RHEE, 1)
                dx_tallone = abs(traj.RHEE(cicli_passi(i, 1), 1) - traj.RHEE(cicli_passi(i, 2), 1));
                dy_tallone = abs(traj.RHEE(cicli_passi(i, 1), 2) - traj.RHEE(cicli_passi(i, 2), 2));
                lunghezza_passo_destro(end+1) = sqrt(dx_tallone^2 + dy_tallone^2);
                
                % Calcolo tempi di appoggio destro
                if i+1 <= length(tempi_appoggio_tallone)
                    tempi_appoggio_destro(end+1) = tempi_appoggio_tallone(i+1) - tempi_appoggio_tallone(i);
                end
            end
        else  % Ciclo sinistro
            if cicli_passi(i, 2) <= size(traj.LHEE, 1)
                dx_tallone = abs(traj.LHEE(cicli_passi(i, 1), 1) - traj.LHEE(cicli_passi(i, 2), 1));
                dy_tallone = abs(traj.LHEE(cicli_passi(i, 1), 2) - traj.LHEE(cicli_passi(i, 2), 2));
                lunghezza_passo_sinistro(end+1) = sqrt(dx_tallone^2 + dy_tallone^2);
                
                % Calcolo tempi di appoggio sinistro
                if i+1 <= length(tempi_appoggio_tallone)
                    tempi_appoggio_sinistro(end+1) = tempi_appoggio_tallone(i+1) - tempi_appoggio_tallone(i);
                end
            end
        end
    end
    
    % Preparazione output con gestione dei casi di dati mancanti
    output.lunghezza_media_passo_destro = 0;
    output.lunghezza_media_passo_sinistro = 0;
    
    output.durata_media_appoggio_destro = 0;
    output.durata_media_appoggio_sinistro = 0;
    
    output.variabilita_appoggio_destro = 0;
    output.variabilita_appoggio_sinistro = 0;
    
    % Calcoli solo se ci sono dati
    if ~isempty(lunghezza_passo_destro)
        output.lunghezza_media_passo_destro = mean(lunghezza_passo_destro);
    end
    
    if ~isempty(lunghezza_passo_sinistro)
        output.lunghezza_media_passo_sinistro = mean(lunghezza_passo_sinistro);
    end
    
    if ~isempty(tempi_appoggio_destro)
        output.durata_media_appoggio_destro = mean(tempi_appoggio_destro);
        output.variabilita_appoggio_destro = std(tempi_appoggio_destro);
    end
    
    if ~isempty(tempi_appoggio_sinistro)
        output.durata_media_appoggio_sinistro = mean(tempi_appoggio_sinistro);
        output.variabilita_appoggio_sinistro = std(tempi_appoggio_sinistro);
    end
end