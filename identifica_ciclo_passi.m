function [cicli_passi, tempi_appoggio_tallone] = identifica_ciclo_passi(RHEE_filt, tr)
    % Funzione per identificare i cicli del passo utilizzando il segnale filtrato del marker RHEE
    % Input:
    %   RHEE_filt - segnale filtrato del marker RHEE
    %   tr - numero del trial corrente
    % Output:
    %   cicli_passi - matrice Nx2 contenente gli intervalli di inizio e fine di ciascun ciclo del passo
    %   tempi_appoggio_tallone - tempi di appoggio del tallone (minimi individuati)
    %   tempi_stacco_punta - tempi di stacco della punta (massimi individuati, non utilizzati in questa versione)

    % Discriminante per l'altezza per il riconoscimento dei picchi
    altezza_discriminante = 91.5; 
    
    % Trova i picchi massimi
    [massimo_valore, massima_locazione] = findpeaks(RHEE_filt, "MinPeakHeight", altezza_discriminante);
    massima_locazione = [1; massima_locazione; length(RHEE_filt)];
    
    % Trova i minimi tra i picchi massimi
    minima_locazione = [];
    minimo_valore = [];
    j = 1;
    for i = 1:length(massima_locazione)-1
        if min(RHEE_filt(massima_locazione(i):massima_locazione(i+1))) < 60
            [minimo_valore(j), minima_locazione(j)] = min(RHEE_filt(massima_locazione(i):massima_locazione(i+1)));
            minima_locazione(j) = minima_locazione(j) + massima_locazione(i) - 1;
            j = j + 1;
        end
    end

    % Plot del segnale con i minimi individuati
    % figure;
    % plot(1:length(RHEE_filt), RHEE_filt);
    % hold on;
    % scatter(minima_locazione', minimo_valore, 'r', 'filled');
    % title(['Componente Z del Marker RHEE con Minimi per trial ' num2str(tr)]);
    % xlabel('Frame');
    % ylabel('Componente Z');
    % legend('Componente Z', 'Minimo');
    % 
    % Identificazione dei cicli del passo
    cicli_passi = zeros(length(minima_locazione)-1, 2);
    for i = 1:length(minima_locazione)-1
        inizio_ciclo = minima_locazione(i);
        fine_ciclo = minima_locazione(i+1) - 1;
        if i == length(minima_locazione)-1
            fine_ciclo = minima_locazione(i+1);
        end
        cicli_passi(i, :) = [inizio_ciclo, fine_ciclo];
    end
    
    % Output dei tempi di appoggio del tallone (minimi individuati)
    tempi_appoggio_tallone = minima_locazione;
end