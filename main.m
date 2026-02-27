clear all
close all
clc
warning off

% Analizzare e discutere la cinematica del cammino e le attivazioni muscolari di due soggetti 
% patologici confrontandoli con i pattern di soggetti sani.


% *************************************************************************************************
global markers % Nomi dei marker per identificare le posizioni sul corpo umano
global Antro % Misure antropometriche (es. distanza tra marker) utili per stimare le articolazioni
global muscle_code % Codice dei muscoli
global emg_fsamp % Frequenza di campionamento dei segnali EMG

markers = {'LASI'; 'RASI'; 'LPSI'; 'RPSI'; 'LTHI'; 'LKNE'; 'LTIB'; 'LANK'; 'LHEE'; 'LTOE'; ...
    'RTHI'; 'RKNE'; 'RTIB'; 'RANK'; 'RHEE'; 'RTOE'};

% *********(runnare nella cartella scripts)*********
%**********(per risalvare i risultati scommentare i save: indicati da tre % % %)*********

%% 1. Calcolo degli angoli articolari all’anca, ginocchio e caviglia.

% Percorso principale
base_path = pwd;
main_path = fileparts(base_path); % Ottieni il percorso di "tesina" a partire da "scripts"

% Percorsi relativi ai dati e ai risultati
data_paths = {fullfile(main_path, 'signals', 'S1'), fullfile(main_path, 'signals', 'S2')};
results_path = fullfile(main_path, 'results','angoli_articolari'); % Cartella dei risultati
subject_labels = {'S1', 'S2'};
trial_count = 3; % Numero di trial per soggetto

% Ciclo sui soggetti
for s = 1:length(data_paths)
    data_path = data_paths{s};
    subject_label = subject_labels{s};
    
    % Ciclo sui trial
    for trial = 1:trial_count
        % Carica il file corrispondente al trial
        filename = sprintf('%s_%d.mat', subject_label, trial);
        load(fullfile(data_path, filename)); % Carica traj e sd_sig

        % Interpolazione per riempire i NaN nei dati cinematici
        fields = fieldnames(traj);
        for i = 1:length(fields)
            if any(isnan(traj.(fields{i})))
                valid_indices = find(isfinite(traj.(fields{i})));
                traj.(fields{i}) = interp1(valid_indices, traj.(fields{i})(valid_indices), 1:length(traj.(fields{i})), 'linear', 'extrap');
            end
        end

        [loc_ref, JC] = calc_references(traj, Antro);

        % Calcola gli angoli articolari utilizzando la nuova funzione generica
        angoli_anca_sx = calcolo_angoli(loc_ref.Pelvis, loc_ref.Femur_left);
        angoli_anca_dx = calcolo_angoli(loc_ref.Pelvis, loc_ref.Femur_right);
        angoli_ginocchio_sx = calcolo_angoli(loc_ref.Femur_left, loc_ref.Shank_left);
        angoli_ginocchio_dx = calcolo_angoli(loc_ref.Femur_right, loc_ref.Shank_right);
        angoli_caviglia_sx = calcolo_angoli(loc_ref.Shank_left, loc_ref.Foot_left);
        angoli_caviglia_dx = calcolo_angoli(loc_ref.Shank_right, loc_ref.Foot_right);

        % Aggiungi un offset di 90 gradi all'angolo della caviglia (seconda colonna)
        angoli_caviglia_sx(:,2) = angoli_caviglia_sx(:,2) + 90;
        angoli_caviglia_dx(:,2) = angoli_caviglia_dx(:,2) + 90;

        
        % % Salva i risultati (già salvati)  %scommentare se si vogliono risalvare i dati
        % save(fullfile(results_path, sprintf('angoli_anca_sx_%s_%d.mat', subject_label, trial)), 'angoli_anca_sx');
        % save(fullfile(results_path, sprintf('angoli_anca_dx_%s_%d.mat', subject_label, trial)), 'angoli_anca_dx');
        % save(fullfile(results_path, sprintf('angoli_ginocchio_sx_%s_%d.mat', subject_label, trial)), 'angoli_ginocchio_sx');
        % save(fullfile(results_path, sprintf('angoli_ginocchio_dx_%s_%d.mat', subject_label, trial)), 'angoli_ginocchio_dx');
        % save(fullfile(results_path, sprintf('angoli_caviglia_sx_%s_%d.mat', subject_label, trial)), 'angoli_caviglia_sx');
        % save(fullfile(results_path, sprintf('angoli_caviglia_dx_%s_%d.mat', subject_label, trial)), 'angoli_caviglia_dx');
    end
end

disp('Calcolo angoli anca, ginocchio e caviglia: Completato');
% *************************************************************************************************

%% 2. Identificazione dei cicli del passo
% Percorso principale
base_path = pwd;
main_path = fileparts(base_path); % Ottieni il percorso di "tesina" a partire da "scripts"

% Percorsi relativi ai dati e ai risultati
data_paths = {fullfile(main_path, 'signals', 'S1'), fullfile(main_path, 'signals', 'S2')};
results_path = fullfile(main_path, 'results', 'cicli_passi'); % Cartella dei risultati
subject_labels = {'S1', 'S2'};
trial_count = 3; % Numero di trial per soggetto


% viene considerato il marker posto sul tallone destro per effettuare il calcolo (RHEE)
% Parametri del filtro
fc_TRAJ = 100;
Rp = 0.5; 
Rs = 30; 
Wp = 5 / (fc_TRAJ / 2); 
Ws = 10 / (fc_TRAJ / 2);

% Calcolo dei coefficienti del filtro Chebyshev
[ord, Wn] = cheb1ord(Wp, Ws, Rp, Rs); 
[b_l, a_l] = cheby1(ord, Rp, Wn, 'low');

% Ciclo su soggetti e trial
for s = 1:length(data_paths)
    data_path = data_paths{s};
    subject_label = subject_labels{s};
    
    for trial = 1:trial_count
        % Carica il file del trial corrente
        filename = sprintf('%s_%d.mat', subject_label, trial);
        load(fullfile(data_path, filename)); 
        
        % Filtraggio del segnale RHEE
        RHEE_component = double(traj.RHEE(:, 3));
        RHEE_filt = filtfilt(b_l, a_l, RHEE_component);

        % Identificazione dei cicli del passo
        [cicli_passi, tempi_appoggio_tallone] = identifica_ciclo_passi(RHEE_filt, trial);

        % Crea una struttura per salvare i risultati
        ciclo_passi = struct();
        ciclo_passi.cicli_passi = cicli_passi;
        ciclo_passi.tempi_appoggio_tallone = tempi_appoggio_tallone;

        % % Salva i risultati (già salvati)  %scommentare se si vogliono risalvare i dati
        %save(fullfile(results_path, sprintf('ciclo_passi_%s_%d.mat', subject_label, trial)), 'ciclo_passi');
    end
end
disp('Identificazione cicli passo: Completato');
% Le immagini che rappresentano i cicli del passo sono salvate nella
% directory results/cicli passi, identificati con S1_1 ecc, ottenute con la
% funzione analisi_cammino
% *************************************************************************************************

%% 3. Valutazione le caratteristiche del cammino 
% Percorso principale
base_path = pwd;
main_path = fileparts(base_path); % Ottieni il percorso di "tesina" a partire da "scripts"

% Percorsi relativi ai dati e ai risultati
data_paths = {fullfile(main_path, 'signals', 'S1'), fullfile(main_path, 'signals', 'S2')};
results_path = fullfile(main_path, 'results',  'analisi_cammino'); % Cartella dei risultati
subject_labels = {'S1', 'S2'};
trial_count = 3; % Numero di trial per soggetto


% Ciclo su soggetti e trial
for s = 1:length(data_paths)
    data_path = data_paths{s};
    subject_label = subject_labels{s};
    
    for trial = 1:trial_count
        % Carica il file del trial corrente
        filename = sprintf('%s_%d.mat', subject_label, trial);
        load(fullfile(data_path, filename)); 
        
        % Carica i dati dei cicli del passo
        name = sprintf('ciclo_passi_%s_%d.mat', subject_label, trial);
        load(fullfile(main_path, 'results', 'cicli_passi', name)); 

        [loc_ref, JC] = calc_references(traj, Antro);
        
        % Esegui l'analisi del cammino
        output = analisi_cammino(ciclo_passi.cicli_passi,ciclo_passi.tempi_appoggio_tallone, traj);
        
        % % Salva i risultati dell'analisi (già salvati)  %scommentare se si vogliono risalvare i dati
        %save(fullfile(results_path, sprintf('analisi_cammino_%s_%d.mat', subject_label, trial)), 'output');
    end
end
disp('Valutazione cammino: Completato');

% *************************************************************************************************

%% 4. Calcolo dell’andamento medio e della variabilità degli angoli articolari all’interno del ciclo del passo bilateralmente

data_paths = {fullfile(main_path, 'signals', 'S1'),...
              fullfile(main_path, 'signals', 'S2')}; % Path dei segnali
results_path = fullfile(main_path, 'results', 'angoli_articolari'); % Path dei risultati angoli articolari
subject_labels = {'S1', 'S2'};
trial_count = 3;  % Numero di trial per ogni soggetto
articolazioni = {'anca', 'ginocchio', 'caviglia'};  % Nomi delle articolazioni
acquisizioni = {'dx', 'sx'};  % Nomi delle acquisizioni per destra e sinistra
    
% Ciclo su soggetti e trial
for s = 1:length(data_paths)
    data_path = data_paths{s};
    subject_label = subject_labels{s};
    
    for trial = 1:trial_count
        % Carica i dati degli angoli articolari per il trial corrente
        filename_anca_dx = sprintf('angoli_anca_dx_%s_%d.mat', subject_label, trial);
        filename_ginocchio_dx = sprintf('angoli_ginocchio_dx_%s_%d.mat', subject_label, trial);
        filename_caviglia_dx = sprintf('angoli_caviglia_dx_%s_%d.mat', subject_label, trial);
        filename_anca_sx = sprintf('angoli_anca_sx_%s_%d.mat', subject_label, trial);
        filename_ginocchio_sx = sprintf('angoli_ginocchio_sx_%s_%d.mat', subject_label, trial);
        filename_caviglia_sx = sprintf('angoli_caviglia_sx_%s_%d.mat', subject_label, trial);
        
        % Carica i file dei dati angolari
        load(fullfile(results_path, filename_anca_dx));  % Carica angoli dell'anca dx
        load(fullfile(results_path, filename_ginocchio_dx));  % Carica angoli del ginocchio dx
        load(fullfile(results_path, filename_caviglia_dx));  % Carica angoli della caviglia dx
        load(fullfile(results_path, filename_anca_sx));  % Carica angoli dell'anca sx
        load(fullfile(results_path, filename_ginocchio_sx));  % Carica angoli del ginocchio sx
        load(fullfile(results_path, filename_caviglia_sx));  % Carica angoli della caviglia sx

        % Prepara i dati per la funzione di calcolo della variabilità
        angoli_dx = struct('anca', angoli_anca_dx, 'ginocchio', angoli_ginocchio_dx, 'caviglia', angoli_caviglia_dx);
        angoli_sx = struct('anca', angoli_anca_sx, 'ginocchio', angoli_ginocchio_sx, 'caviglia', angoli_caviglia_sx);

        % Calcola l'andamento medio e la variabilità (deviazione standard, CV) per il lato destro
        [media_angoli_dx, dev_std_angoli_dx, cv_angoli_dx] = calcola_variabilita_angoli(angoli_dx);
        
        % Calcola l'andamento medio e la variabilità (deviazione standard, CV) per il lato sinistro
        [media_angoli_sx, dev_std_angoli_sx, cv_angoli_sx] = calcola_variabilita_angoli(angoli_sx);
        
        % Crea la struttura per salvare i risultati
        analisi_angoli = struct();
        analisi_angoli.dx = struct('media_anca', media_angoli_dx.anca, 'dev_std_anca', dev_std_angoli_dx.anca, 'cv_anca', cv_angoli_dx.anca, ...
                                   'media_ginocchio', media_angoli_dx.ginocchio, 'dev_std_ginocchio', dev_std_angoli_dx.ginocchio, 'cv_ginocchio', cv_angoli_dx.ginocchio, ...
                                   'media_caviglia', media_angoli_dx.caviglia, 'dev_std_caviglia', dev_std_angoli_dx.caviglia, 'cv_caviglia', cv_angoli_dx.caviglia);
        analisi_angoli.sx = struct('media_anca', media_angoli_sx.anca, 'dev_std_anca', dev_std_angoli_sx.anca, 'cv_anca', cv_angoli_sx.anca, ...
                                   'media_ginocchio', media_angoli_sx.ginocchio, 'dev_std_ginocchio', dev_std_angoli_sx.ginocchio, 'cv_ginocchio', cv_angoli_sx.ginocchio, ...
                                   'media_caviglia', media_angoli_sx.caviglia, 'dev_std_caviglia', dev_std_angoli_sx.caviglia, 'cv_caviglia', cv_angoli_sx.caviglia);
        
        % % Salva i risultati (già salvati)  %scommentare se si vogliono risalvare i dati
        %save(fullfile(main_path,'results\analisi_angoli_articolari', sprintf('analisi_angoli_%s_%d.mat', subject_label, trial)), 'analisi_angoli');
        
    end
end

disp('Calcolo andamento angoli articolari: Completato');
% *************************************************************************************************

%% 5. Calcolo dell’andamento medio e della variabilità delle attivazioni muscolari (in termini di inviluppo) all’interno del ciclo del passo bilateralmente
% Frequenza di campionamento dei segnali EMG
emg_fsamp = 1000;

% Codici dei muscoli corrispondenti ai segnali EMG
muscle_code = ["LRF", "RRF", "LVL", "RVL", "LST", "RST", "LBF", "RBF", "LTA", "RTA", "LGAS", "RGAS"];

% Percorso principale
base_path = pwd;
main_path = fileparts(base_path); % Ottieni il percorso di "tesina" a partire da "scripts"

% Percorsi relativi ai dati e ai risultati
data_paths = {fullfile(main_path, 'signals', 'S1'), fullfile(main_path, 'signals', 'S2')};
results_path = fullfile(main_path, 'results', 'emg_results'); % Cartella dei risultati
subject_labels = {'S1', 'S2'};
trial_count = 3; % Numero di trial per soggetto

fc_TRAJ = 100;
Rp = 0.5; 
Rs = 30; 
Wp = 5 / (fc_TRAJ / 2); 
Ws = 10 / (fc_TRAJ / 2);

% Calcolo dei coefficienti del filtro Chebyshev
[ord, Wn] = cheb1ord(Wp, Ws, Rp, Rs); 
[b_l, a_l] = cheby1(ord, Rp, Wn, 'low');

% Parametri per il filtraggio
f_high = 10;  % Frequenza di taglio del filtro passa-alto (Hz)
f_notch = [50 60];  % Frequenze del filtro notch per rimuovere l'interferenza di linea (Hz)
BW = 0.01;  % Larghezza di banda del filtro notch (tipicamente una piccola frazione, come 0.01)

% Filtro passa-alto per rimuovere le basse frequenze
[b_high, a_high] = butter(2, f_high / (emg_fsamp / 2), 'high');

% Filtro passa-basso per l'inviluppo
f_low_env = 9;  % Frequenza di taglio del filtro passa-basso per l'inviluppo (Hz)
[b_env, a_env] = butter(2, f_low_env / (emg_fsamp / 2), 'low');

% Ciclo sui soggetti e trial
for s = 1:length(subject_labels)
    subject_label = subject_labels{s};
    data_path = data_paths{s};
    
    for trial = 1:trial_count
        % Carica il file del trial corrente
        filename = sprintf('%s_%d.mat', subject_label, trial);
        if exist(fullfile(data_path, filename), 'file') == 2
            load(fullfile(data_path, filename));  % Carica la struttura sd_sig con i segnali EMG
            
            % Pre-elaborazione dei segnali EMG
            for i = 1:length(muscle_code)
                muscle_name = muscle_code(i);
                
                if isfield(sd_sig, muscle_name)
                    emg_signal = sd_sig.(muscle_name);

                    % % Salvare il grafico del segnale EMG dopo il filtraggio (già salvato)
                    % figure('Visible', 'off');  % Creare una figura invisibile per prevenire la visualizzazione
                    % plot(emg_signal);
                    % title(sprintf('Segnale EMG %s - Soggetto: %s, Trial: %d (Originale)', muscle_name, subject_label, trial));
                    % xlabel('Campioni');
                    % ylabel('Ampiezza');
                    % saveas(gcf, fullfile(results_path, sprintf('emg_original_%s_%s_%d.png', muscle_name, subject_label, trial)));
                    % close(gcf);  % Chiudere la figura per evitare sovrapposizioni

                    % Interpolazione per NaN
                    if any(isnan(emg_signal))
                        valid_indices = find(isfinite(emg_signal));
                        emg_signal = interp1(valid_indices, emg_signal(valid_indices), 1:length(emg_signal), 'linear', 'extrap');
                    end
                    
                    % Filtraggio passa-alto
                    emg_signal = filtfilt(b_high, a_high, emg_signal);
                    
                    % Filtraggio notch per rimuovere interferenza di linea
                    for fn = f_notch
                        [b_notch, a_notch] = iirnotch(fn/(emg_fsamp/2), BW);
                        emg_signal = filtfilt(b_notch, a_notch, emg_signal);
                    end
                    
                    % Rettifica del segnale EMG
                    rectified_signal = abs(emg_signal);
                    
                    % Applicazione del filtro passa-basso per ottenere l'inviluppo
                    envelope = filtfilt(b_env, a_env, rectified_signal);
                    
                    % Normalizzazione rispetto al valore massimo
                    envelope = envelope / max(envelope);
                    
                    % Salva il segnale processato
                    sd_sig.(muscle_name) = envelope;

                    % % Salvare il grafico del segnale EMG dopo il filtraggio (già salvato)
                    % figure;
                    % plot(envelope);
                    % title(sprintf('Segnale EMG %s - Soggetto: %s, Trial: %d (Filtrato)', muscle_name, subject_label, trial));
                    % xlabel('Campioni');
                    % ylabel('Ampiezza Normalizzata');
                    % saveas(gcf, fullfile(results_path, sprintf('emg_filtered_%s_%s_%d.png', muscle_name, subject_label, trial)));
                    % close(gcf);
                else
                    warning('Il muscolo "%s" non è presente nel soggetto "%s", trial %d.', muscle_name, subject_label, trial);
                end
            end
            
            % Filtraggio del segnale RHEE
            RHEE_component = double(traj.RHEE(:, 3));
            RHEE_filt = filtfilt(b_l, a_l, RHEE_component);

            % Identificazione dei cicli del passo
            [cicli_passi, tempi_appoggio_tallone] = identifica_ciclo_passi(RHEE_filt, trial);

            % Normalizzazione temporale dei segnali EMG
            emg_normalized = struct();
            for i = 1:length(muscle_code)
                muscle_name = muscle_code{i};
                if isfield(sd_sig, muscle_name)
                    signal = sd_sig.(muscle_name);
                    emg_normalized.(muscle_name) = zeros(length(cicli_passi)-1, 101);  % 101 punti percentuali
                    
                    for j = 1:length(cicli_passi)-1
                        inizio = cicli_passi(j, 1);
                        fine = cicli_passi(j + 1, 1) - 1;
                        ciclo = signal(inizio:fine);
                        ciclo_resampled = interp1(linspace(0, 1, length(ciclo)), ciclo, linspace(0, 1, 101));  % Normalizzazione temporale
                        emg_normalized.(muscle_name)(j, :) = ciclo_resampled;
                    end
                end
            end
            
            % Calcolo della media e della variabilità dei segnali EMG
            emg_results = struct();
            for i = 1:length(muscle_code)
                muscle_name = muscle_code{i};
                if isfield(emg_normalized, muscle_name)
                    signal_matrix = emg_normalized.(muscle_name);
                    emg_results.(muscle_name).media = mean(signal_matrix, 1);
                    emg_results.(muscle_name).dev_std = std(signal_matrix, 0, 1);
                    emg_results.(muscle_name).cv = (emg_results.(muscle_name).dev_std ./ emg_results.(muscle_name).media) * 100;
                    emg_results.(muscle_name).cv(isnan(emg_results.(muscle_name).cv) | isinf(emg_results.(muscle_name).cv)) = 0;  % Gestione NaN e Inf
                end
            end
            
            % % Salva i risultati (già salvati)  %scommentare se si vogliono risalvare i dati
            % save(fullfile(results_path, sprintf('emg_results_%s_%d.mat', subject_label, trial)), 'emg_results');
        end
    end
end
disp('Valutazione andamento attività muscolari: Completato');


%% Grafici per relazione
% % La parte di codice relativa alla creazione delle immagini è commentata
% % per alleggerire il tutto, le immagini sono tutte salvate in results.

% %visualizzazione risultati 1.
% % Percorso principale
% base_path = pwd;
% main_path = fileparts(base_path); % Ottieni il percorso di "tesina" a partire da "scripts"
% 
% % Percorsi relativi ai dati e ai risultati
% data_paths = {fullfile(main_path, 'signals', 'S1'), fullfile(main_path, 'signals', 'S2')};
% results_path = fullfile(main_path, 'results', 'angoli_articolari'); % Cartella dei risultati
% subject_labels = {'S1', 'S2'};
% trial_count = 3; % Numero di trial per soggetto
% 
% % Creare la cartella di destinazione se non esiste
% if ~exist(results_path, 'dir')
%     mkdir(results_path);
% end
% 
% % Ciclo sui soggetti
% for s = 1:length(data_paths)
%     data_path = data_paths{s};
%     subject_label = subject_labels{s};
% 
%     % Ciclo sui trial
%     for trial = 1:trial_count
%         % Carica il file corrispondente al trial
%         filename = sprintf('%s_%d.mat', subject_label, trial);
%         load(fullfile(data_path, filename)); % Carica traj e sd_sig
% 
%         % Interpolazione per riempire i NaN nei dati cinematici
%         fields = fieldnames(traj);
%         for i = 1:length(fields)
%             if any(isnan(traj.(fields{i})))
%                 valid_indices = find(isfinite(traj.(fields{i})));
%                 traj.(fields{i}) = interp1(valid_indices, traj.(fields{i})(valid_indices), 1:length(traj.(fields{i})), 'linear', 'extrap');
%             end
%         end
% 
%         [loc_ref, JC] = calc_references(traj, Antro);
% 
%         % Calcola gli angoli articolari utilizzando la nuova funzione generica
%         angoli_anca_sx = calcolo_angoli(loc_ref.Pelvis, loc_ref.Femur_left);
%         angoli_anca_dx = calcolo_angoli(loc_ref.Pelvis, loc_ref.Femur_right);
%         angoli_ginocchio_sx = calcolo_angoli(loc_ref.Femur_left, loc_ref.Shank_left);
%         angoli_ginocchio_dx = calcolo_angoli(loc_ref.Femur_right, loc_ref.Shank_right);
%         angoli_caviglia_sx = calcolo_angoli(loc_ref.Shank_left, loc_ref.Foot_left);
%         angoli_caviglia_dx = calcolo_angoli(loc_ref.Shank_right, loc_ref.Foot_right);
% 
%         % Aggiungi un offset di 90 gradi all'angolo della caviglia (seconda colonna)
%         angoli_caviglia_sx(:,2) = angoli_caviglia_sx(:,2) + 90;
%         angoli_caviglia_dx(:,2) = angoli_caviglia_dx(:,2) + 90;
% 
%         % % Salva i risultati
%         % save(fullfile(results_path, sprintf('angoli_anca_sx_%s_%d.mat', subject_label, trial)), 'angoli_anca_sx');
%         % save(fullfile(results_path, sprintf('angoli_anca_dx_%s_%d.mat', subject_label, trial)), 'angoli_anca_dx');
%         % save(fullfile(results_path, sprintf('angoli_ginocchio_sx_%s_%d.mat', subject_label, trial)), 'angoli_ginocchio_sx');
%         % save(fullfile(results_path, sprintf('angoli_ginocchio_dx_%s_%d.mat', subject_label, trial)), 'angoli_ginocchio_dx');
%         % save(fullfile(results_path, sprintf('angoli_caviglia_sx_%s_%d.mat', subject_label, trial)), 'angoli_caviglia_sx');
%         % save(fullfile(results_path, sprintf('angoli_caviglia_dx_%s_%d.mat', subject_label, trial)), 'angoli_caviglia_dx');
% 
%         % Plot degli angoli articolari
%         joints = {'anca', 'ginocchio', 'caviglia'};
%         for j = 1:length(joints)
%             joint_name = joints{j};
% 
%             % Carica i dati degli angoli articolari
%             filename_sx = fullfile(results_path, sprintf('angoli_%s_sx_%s_%d.mat', joint_name, subject_label, trial));
%             filename_dx = fullfile(results_path, sprintf('angoli_%s_dx_%s_%d.mat', joint_name, subject_label, trial));
%             load(filename_sx, sprintf('angoli_%s_sx', joint_name));
%             load(filename_dx, sprintf('angoli_%s_dx', joint_name));
% 
%             % Estrarre i dati per ogni articolazione e lato
%             joint_data_sx = eval(sprintf('angoli_%s_sx', joint_name));
%             joint_data_dx = eval(sprintf('angoli_%s_dx', joint_name));
% 
%             % Creare il grafico per il lato sinistro
%             figure;
%             subplot(2, 1, 1);
%             plot(joint_data_sx(:, 1), 'r', 'DisplayName', 'x'); hold on;
%             plot(joint_data_sx(:, 2), 'g', 'DisplayName', 'y');
%             plot(joint_data_sx(:, 3), 'b', 'DisplayName', 'z');
%             title(sprintf('%s Sinistra - Soggetto: %s, Trial: %d', joint_name, subject_label, trial));
%             xlabel('Frame');
%             ylabel('Angolo (gradi)');
%             legend;
%             grid on;
% 
%             % Creare il grafico per il lato destro
%             subplot(2, 1, 2);
%             plot(joint_data_dx(:, 1), 'r', 'DisplayName', 'x'); hold on;
%             plot(joint_data_dx(:, 2), 'g', 'DisplayName', 'y');
%             plot(joint_data_dx(:, 3), 'b', 'DisplayName', 'z');
%             title(sprintf('%s Destra - Soggetto: %s, Trial: %d', joint_name, subject_label, trial));
%             xlabel('Frame');
%             ylabel('Angolo (gradi)');
%             legend;
%             grid on;
% 
%             % Salvare il grafico con un nome appropriato
%             save_filename = sprintf('%s_%s_trial_%d.png', joint_name, subject_label, trial);
%             saveas(gcf, fullfile(results_path, save_filename));
%             close(gcf); % Chiudere la figura per evitare sovrapposizioni
%         end
%     end
% end
% 
% %Plot variabilità angoli articolari 3.
% 
% %**************serve per creare i grafici e salvarli. I grafici sono già presenti nella cartella .../results/analisi_angoli_articolari/plot**************
% 
% save_path = fullfile(main_path, 'results\analisi_angoli_articolari\plots\');
% mkdir(save_path);  % Crea la cartella se non esiste
% 
% % Definizione delle articolazioni e dei gradi di libertà
% joints = {'anca_sx', 'anca_dx', 'ginocchio_sx', 'ginocchio_dx', 'caviglia_sx', 'caviglia_dx'};
% angoli = {'Sagittale', 'Frontale', 'Trasversale'};
% 
% % Ciclo su tutti i soggetti e i trial
% data_paths = {fullfile(main_path, 'signals\S1\'), fullfile(main_path, 'signals\S2\')};
% subject_labels = {'S1', 'S2'};
% trial_count = 3;
% 
% % Ciclo su soggetti e trial
% for s = 1:length(subject_labels)
%     subject_label = subject_labels{s};
% 
%     for trial = 1:trial_count
%         % Carica il file del trial corrente
%         filename = sprintf('%s_%d.mat', subject_label, trial);
%         load(fullfile(data_paths{s}, filename)); 
% 
%         % Carica i dati dei cicli del passo
%         name = sprintf('ciclo_passi_%s_%d.mat', subject_label, trial);
%         load(fullfile(main_path,'results/cicli_passi', name)); 
% 
%         % Esegui l'analisi del cammino
%         output = analisi_cammino(ciclo_passi.cicli_passi, ciclo_passi.tempi_appoggio_tallone, traj);
% 
%         % Salva l'analisi del cammino
%         save(fullfile(main_path, 'results\analisi_cammino\', ...
%             sprintf('analisi_cammino_%s_%d.mat', subject_label, trial)), 'output');
% 
%         % Plot degli angoli articolari
%         for i = 1:length(joints)
%             joint = joints{i};
% 
%             % Carica il file degli angoli
%             filename = fullfile(main_path, 'results\angoli_articolari\', ...
%                 sprintf('angoli_%s_%s_%d.mat', joint, subject_label, trial));
% 
%             % Verifica esistenza file
%             if exist(filename, 'file')
%                 load(filename);
% 
%                 % Crea figura per questa articolazione
%                 fig = figure('Visible', 'off');
%                 set(fig, 'Position', [100, 100, 1200, 800]);
% 
%                 % Determina il nome della variabile degli angoli
%                 switch joint
%                     case 'anca_sx'
%                         angles = angoli_anca_sx;
%                     case 'anca_dx'
%                         angles = angoli_anca_dx;
%                     case 'ginocchio_sx'
%                         angles = angoli_ginocchio_sx;
%                     case 'ginocchio_dx'
%                         angles = angoli_ginocchio_dx;
%                     case 'caviglia_sx'
%                         angles = angoli_caviglia_sx;
%                     case 'caviglia_dx'
%                         angles = angoli_caviglia_dx;
%                 end
% 
%                 for j = 1:3
%                     subplot(3, 1, j);
%                     % Plot dell'angolo
%                     plot(0:0.5:((size(angles, 1)-1)/2), angles(:, j), 'LineWidth', 1.5);
% 
%                     title(['Angolo ' angoli{j} ' per ' joint ' - ' subject_label ' Trial ' num2str(trial)]);
%                     xlabel('Gait cycle %');
%                     ylabel('Ampiezza Angolo (gradi)');
%                 end
% 
%                 % Salva il plot nella cartella analisi_cammino
%                 plot_filename = fullfile(save_path, sprintf('angoli_%s_%s_trial%d.png', joint, subject_label, trial));
%                 saveas(fig, plot_filename);
%                 close(fig);
%             end
%         end
%     end
% end
% 
% %Plot variabilità angoli articolari sui diversi cicli
% %
% %**************serve per creare i grafici e salvarli. I grafici sono già presenti nella cartella .../results/emg_results**************
% %
% 
% % Percorso ai dati dei risultati EMG
% result_path = fullfile(main_path, 'results\emg_results\');
% subject_labels = {'S1', 'S2'};  % Soggetti da analizzare
% trial_count = 3;  % Numero di trial per ogni soggetto
% 
% % Codici dei muscoli corrispondenti ai segnali EMG
% muscle_code = ["LRF", "RRF", "LVL", "RVL", "LST", "RST", "LBF", "RBF", "LTA", "RTA", "LGAS", "RGAS"];
% 
% % Colori da usare per i diversi trial
% colors = {'r', 'g', 'b'};
% 
% % Ciclo sui soggetti
% for s = 1:length(subject_labels)
%     subject_label = subject_labels{s};
% 
%     % Ciclo sui muscoli
%     for i = 1:length(muscle_code)
%         muscle_name = muscle_code{i};
%         figure;
% 
%         % Ciclo sui trial
%         for trial = 1:trial_count
%             % Carica il file dei risultati EMG per il trial corrente
%             filename = sprintf('emg_results_%s_%d.mat', subject_label, trial);
%             if exist(fullfile(result_path, filename), 'file') == 2
%                 load(fullfile(result_path, filename));  % Carica la struttura emg_results
% 
%                 if isfield(emg_results, muscle_name)
%                     % Media
%                     subplot(3, 1, 1);
%                     plot(emg_results.(muscle_name).media, colors{trial}, 'LineWidth', 1.5);
%                     hold on;
%                     title(sprintf('Media EMG %s - Soggetto: %s', muscle_name, subject_label));
%                     xlabel('Percentuale del Ciclo del Passo');
%                     ylabel('Ampiezza Normalizzata');
%                     grid on;
% 
%                     % Deviazione Standard
%                     subplot(3, 1, 2);
%                     plot(emg_results.(muscle_name).dev_std, colors{trial}, 'LineWidth', 1.5);
%                     hold on;
%                     title(sprintf('Deviazione Standard EMG %s - Soggetto: %s', muscle_name, subject_label));
%                     xlabel('Percentuale del Ciclo del Passo');
%                     ylabel('Deviazione Standard');
%                     grid on;
% 
%                     % Coefficiente di Variazione (CV)
%                     subplot(3, 1, 3);
%                     plot(emg_results.(muscle_name).cv, colors{trial}, 'LineWidth', 1.5);
%                     hold on;
%                     title(sprintf('CV EMG %s - Soggetto: %s', muscle_name, subject_label));
%                     xlabel('Percentuale del Ciclo del Passo');
%                     ylabel('CV (%)');
%                     grid on;
%                 else
%                     warning('Il muscolo "%s" non è presente nel soggetto "%s", trial %d.', muscle_name, subject_label, trial);
%                 end
%             else
%                 warning('Il file dei risultati EMG "%s" non esiste.', filename);
%             end
%         end
% 
%         % Aggiungere la legenda ai grafici
%         subplot(3, 1, 1);
%         legend(arrayfun(@(x) sprintf('Trial %d', x), 1:trial_count, 'UniformOutput', false));
% 
%         subplot(3, 1, 2);
%         legend(arrayfun(@(x) sprintf('Trial %d', x), 1:trial_count, 'UniformOutput', false));
% 
%         subplot(3, 1, 3);
%         legend(arrayfun(@(x) sprintf('Trial %d', x), 1:trial_count, 'UniformOutput', false));
% 
%         % Salvare il grafico
%         saveas(gcf, fullfile(result_path, sprintf('emg_combined_%s_%s.png', muscle_name, subject_label)));
%         close(gcf);
%     end
% end