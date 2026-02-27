function [loc_ref, JC] = calc_references(traj, antro)
    % Funzione per calcolare i sistemi di riferimento per i segmenti scheletrici
    % Input: traj - struttura contenente le coordinate 3D dei marker
    %        antro - struttura contenente i dati antropometrici
    % Output: loc_ref - struttura contenente le coordinate dell'origine e il sistema di riferimento
    %         JC - struttura contenente le coordinate dei centri articolari

    % Dati antropometrici
    LASI_RASI_dist = antro.LASI_RASI_dist;
    leg_length = antro.leg_length;
    knee_width = antro.knee_width;
    ankle_width = antro.ankle_width;

    % Numero di frame nei dati
    num_frames = size(traj.LASI, 1);
    
    % Inizializzazione delle strutture di output
    loc_ref = struct('Pelvis', zeros(num_frames, 9), 'Femur_right', zeros(num_frames, 9), 'Femur_left', zeros(num_frames, 9), 'Shank_right', zeros(num_frames, 9), 'Shank_left', zeros(num_frames, 9), 'Foot_right', zeros(num_frames, 9), 'Foot_left', zeros(num_frames, 9));
    JC = struct('RHJC', zeros(num_frames, 3), 'LHJC', zeros(num_frames, 3), 'RKJC', zeros(num_frames, 3), 'LKJC', zeros(num_frames, 3), 'RAJC', zeros(num_frames, 3), 'LAJC', zeros(num_frames, 3));

    % Parametri fissi
    mDiameter = 10; % Diametro del marker in mm
    mm = mDiameter / 2;
    theta = 0.5;
    beta = 0.314;
    C = mean(leg_length) * 0.115 - 15.3;

    % Ciclo sui frame per calcolare il sistema di riferimento e i centri articolari
    for iFrame = 1:num_frames
        % Calcolo della pelvi
        origin = (traj.LASI(iFrame, :) + traj.RASI(iFrame, :)) / 2;
        y_axis_pelvis = traj.LASI(iFrame, :) - traj.RASI(iFrame, :);
        y_axis_pelvis = normalizzazione_vettore(y_axis_pelvis);

        if isfield(traj, 'SACR')
            PM = traj.SACR(iFrame, :);
        else
            PM = (traj.LPSI(iFrame, :) + traj.RPSI(iFrame, :)) / 2;
        end

        t_axis_pelvis = PM - traj.RASI(iFrame, :);
        z_axis_pelvis = cross(y_axis_pelvis, t_axis_pelvis);
        z_axis_pelvis = normalizzazione_vettore(z_axis_pelvis);
        x_axis_pelvis = cross(y_axis_pelvis, z_axis_pelvis);
        x_axis_pelvis = normalizzazione_vettore(x_axis_pelvis);

        % Calcolo dei centri articolari dell'anca
        Inter_Asis = LASI_RASI_dist;
        AsisTrocDist = 0.1288 * leg_length - 48.56;
        aa = Inter_Asis / 2;
        
        if x_axis_pelvis(1) < 0
            LHJC_x = -(C * cos(theta) * sin(beta) - (AsisTrocDist + mm) * cos(beta));
            LHJC_y = -(-(C * sin(theta) - aa));
            RHJC_x = -C * cos(theta) * sin(beta) - (AsisTrocDist + mm) * cos(beta);
            RHJC_y = -(C * sin(theta) - aa);
        else
            LHJC_x = C * cos(theta) * sin(beta) - (AsisTrocDist + mm) * cos(beta);
            LHJC_y = -(C * sin(theta) - aa);
            RHJC_x = C * cos(theta) * sin(beta) - (AsisTrocDist + mm) * cos(beta);
            RHJC_y = (C * sin(theta) - aa);
        end

        LHJC_z = -C * cos(theta) * cos(beta) - (AsisTrocDist + mm) * sin(beta);
        RHJC_z = -C * cos(theta) * cos(beta) - (AsisTrocDist + mm) * sin(beta);

        RHJC = [RHJC_x, RHJC_y, RHJC_z] + origin;
        LHJC = [LHJC_x, LHJC_y, LHJC_z] + origin;

        loc_ref.Pelvis(iFrame, :) = [x_axis_pelvis, y_axis_pelvis, z_axis_pelvis];
        JC.RHJC(iFrame, :) = RHJC;
        JC.LHJC(iFrame, :) = LHJC;

        % Calcolo del femore
        KneeOs = (mDiameter + knee_width) / 2;
        
        % Femore destro
        RKJC = chordPiG(traj.RTHI(iFrame, :), RHJC, traj.RKNE(iFrame, :), KneeOs);
        JC.RKJC(iFrame, :) = RKJC;
        zax_dx = RHJC - RKJC;
        zax_dx = normalizzazione_vettore(zax_dx);
        tax_dx = traj.RTHI(iFrame, :) - RKJC;
        xax_dx = cross(zax_dx, tax_dx);
        xax_dx = normalizzazione_vettore(xax_dx);
        yax_dx = cross(zax_dx, xax_dx);
        yax_dx = normalizzazione_vettore(yax_dx);
        loc_ref.Femur_right(iFrame, :) = [xax_dx, yax_dx, zax_dx];

        % Femore sinistro
        LKJC = chordPiG(traj.LTHI(iFrame, :), LHJC, traj.LKNE(iFrame, :), KneeOs);
        JC.LKJC(iFrame, :) = LKJC;
        zax_sx = LHJC - LKJC;
        zax_sx = normalizzazione_vettore(zax_sx);
        tax_sx = traj.LTHI(iFrame, :) - LKJC;
        xax_sx = cross(zax_sx, tax_sx);
        xax_sx = normalizzazione_vettore(xax_sx);
        yax_sx = cross(zax_sx, xax_sx);
        yax_sx = normalizzazione_vettore(yax_sx);
        loc_ref.Femur_left(iFrame, :) = [xax_sx, yax_sx, zax_sx];

        % Calcolo della tibia
        AnkleOS = (mDiameter + ankle_width) / 2;

        % Tibia destra
        RAJC = chordPiG(traj.RTIB(iFrame, :), RKJC, traj.RANK(iFrame, :), AnkleOS);
        JC.RAJC(iFrame, :) = RAJC;
        zax_dx = RKJC - RAJC;
        zax_dx = normalizzazione_vettore(zax_dx);
        tax_dx = traj.RTIB(iFrame, :) - RAJC;
        xax_dx = cross(zax_dx, tax_dx);
        xax_dx = normalizzazione_vettore(xax_dx);
        yax_dx = cross(zax_dx, xax_dx);
        yax_dx = normalizzazione_vettore(yax_dx);
        loc_ref.Shank_right(iFrame, :) = [xax_dx, yax_dx, zax_dx];

        % Tibia sinistra
        LAJC = chordPiG(traj.LTIB(iFrame, :), LKJC, traj.LANK(iFrame, :), AnkleOS);
        JC.LAJC(iFrame, :) = LAJC;
        zax_sx = LKJC - LAJC;
        zax_sx = normalizzazione_vettore(zax_sx);
        tax_sx = traj.LTIB(iFrame, :) - LAJC;
        xax_sx = cross(zax_sx, tax_sx);
        xax_sx = normalizzazione_vettore(xax_sx);
        yax_sx = cross(zax_sx, xax_sx);
        yax_sx = normalizzazione_vettore(yax_sx);
        loc_ref.Shank_left(iFrame, :) = [xax_sx, yax_sx, zax_sx];

        % Calcolo del piede
        % Piede destro
        zax_dx = RAJC - traj.RTOE(iFrame, :);
        zax_dx = normalizzazione_vettore(zax_dx);
        tax_dx = RKJC - RAJC;
        yax_dx = cross(zax_dx, tax_dx);
        yax_dx = normalizzazione_vettore(yax_dx);
        xax_dx = cross(yax_dx, zax_dx);
        xax_dx = normalizzazione_vettore(xax_dx);
        loc_ref.Foot_right(iFrame, :) = [xax_dx, yax_dx, zax_dx];

        % Piede sinistro
        zax_sx = LAJC - traj.LTOE(iFrame, :);
        zax_sx = normalizzazione_vettore(zax_sx);
        tax_sx = LKJC - LAJC;
        yax_sx = cross(zax_sx, tax_sx);
        yax_sx = normalizzazione_vettore(yax_sx);
        xax_sx = cross(yax_sx, zax_sx);
        xax_sx = normalizzazione_vettore(xax_sx);
        loc_ref.Foot_left(iFrame, :) = [xax_sx, yax_sx, zax_sx];
    end
end

function vec = normalizzazione_vettore(vec)
    % Funzione per normalizzare un vettore
    vec = vec / norm(vec);
end

function JC = chordPiG(marker1, origin, marker2, offset)
    % Funzione per calcolare il centro articolare utilizzando tre marker e un offset
    JC = origin + (marker1 - marker2) * offset / norm(marker1 - marker2);
end