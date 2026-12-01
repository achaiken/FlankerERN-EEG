
%% AUTOMATED PREPROCESSING SCRIPT: EEG ERN Flanker Task

% This is the main script for preprocessing an EEG flanker task and 
% extracting Event Related Nagativity (ERN) values from it. The flanker
% task used to build this script contained various conditions that differed
% by congruency (0%, 33%, 66%, 100%). To run this script the 
% following toolboxes and functions are required: ICLabel, firfilt plugin 
% (normally bundled with EEGLab), eBridge, Signal Processing Toolbox - 
% multitaper

% The paths and paramaters portion of the code should be updated to reflect 
% the user's data path and prefered preprocessing paramaters. No other 
% changes are required HOWEVER, NOTE that the code makes some important 
% assumptions about the EEGlab file structure (see below).

% All errors are caught and trigger the code to skip the current subject.
% Errors can be viewed in the errorlog stored in */preprocessed/logfiles

% Preprocessing details, including channel and epoch rejection, for each 
% subject can be found in */preprocessing/Extrafiles/*procINFO.mat

% ASSUMPTIONS:
%
% - EEG.event.Event stores the type of event by name. 'Response' must exist
%   and indicates that the subject responded at that timepoint. This may be
%   edited in the script to a numerical marker instead.
%
% - EEG.Reference_Channel exists in the EEG structure and stores the name
%   of the online reference. 
%
% - EEG.epoch(i) contains a subfield .eventACC and .eventCongruency. These
%   fields indicate the accuracy (i.e., the response: correct or incorrect) 
%   and the congruency of the flanker trial.

% NOTE: Re-running the script will overwrite the output of files in the
% datapath. To avoid this remove subjects whose results you are satisfied
% with and do not want overwritten prior to running.


% Data directory MUST be organized as follows:

% |- ROOT
% |
% |____ sub1_folder
% |         |__eeg
% |             |__sub01.vhdr
% |             |__sub01.vmrk
% |             |__sub01.eeg
% |
% |____ sub2_folder
% |         |__eeg
% |             |__sub02.vhdr
% |             |__sub02.vmrk
% |             |__sub02.eeg
% |
% | ...
% |
% |____ subN_folder
% |         |__eeg
% |             |__subN.vhdr
% |             |__subN.vmrk
% |             |__subN.eeg
%

% Authors: Anna Chaiken (MSc) & Masataka Wada (PhD)
% Date: 10/29/2026

%% Set required paths & parameters
clear; clc;

%Toolboxes
addpath('/Applications/MATLAB Toolboxes/eeglab2024.2/plugins/ICLabel/');
addpath('/Applications/MATLAB Toolboxes/eeglab2024.2/plugins/firfilt/');

%Additional functions
addpath('/Users/anna/Documents/MATLAB/ERNCode/func');
    
%Data
inputdir = '/Users/anna/Documents/EEG Data/ERNCode';
outputdir = '/Users/anna/Documents/EEG Data/ERNCode/preprocessed';
addpath(inputdir);
if ~exist(outputdir); mkdir(outputdir); end
if ~exist([outputdir '/logfiles']); mkdir([outputdir '/logfiles']); end
if ~exist([outputdir '/ICAfiles']); mkdir([outputdir '/ICAfiles']); end
if ~exist([outputdir '/ERPplots']); mkdir([outputdir '/ERPplots']); end
if ~exist([outputdir '/Extrafiles']); mkdir([outputdir '/Extrafiles']); end

% Parameters used to clean data. Review and adjust as desired
params.verbose = true;              % set to true if you want images of rejected ICA components to be plotted and saved
params.lpfilter = 45;               % Lowpass Filter in Hz
params.hpfilter = 0.5;              % Highpass Filter in Hz
params.notch = 50;                  % Notch Filter in Hz
params.elecThresh = 4;              % threshold (in stdevs) by which to define a channel as noisy. By spectral content 
params.epowin = [-.5 .5];           % trial time window defined in seconds
params.blwin = [-.2 -.1];           % baseline correction time window defined in seconds. Not used and currently COMMENTED OUT IN SCRIPT
params.threshICs = 80;              % ICLabel threshold used to mark eye component for rejection (in percent)
params.minRecLen = 50;              % the minimum amount of recording needed to pass QC (in percent)
params.minChanKept = 15;            % the minimum amount of channels that can be interpolated to pass QC (in percent)
params.overrideChanRej = true;      % channel interpolation can be overridden here. If true: whem too many channel are flagged the command window displays a warning and interpolates no channels. When false: When too many channels are flagged the subject is recorded and skipped.                                     
params.chans4ERN = ["CZ", "FCZ"];   % channel names to indicate which channels should be used to compute the ERN
params.twinERN = [0 100];           % time window to indicate where the ERN is located (in ms)
params.practiceTr = [1:15];         % index for practice trials. These trials are removed.
params.ERNmean = 1;                 % default method for computing the ERN is the mean of twinERN. To peak pick set field to 0
params.trialDef = {'x100correct', 1,   1, [], []; 'x100incorrect',  0,   1, [], []; ... % structure defining the trials. The first field is the trial name. The second the response accuracy (0 = incorrect).  The third is the percent accuracy. The fourth and fifth are blank to be filled in during preprocessing.
                   'x66correct',  1, .66, [], []; 'x66incorrect',   0, .66, [], []; ...
                   'x33correct',  1, .33, [], []; 'x33incorrect',   0, .33, [], []; ...
                   'x0correct',   1,   0, [], []; 'x0incorrect',    0,   0, [], []};

% Import data
sub_dirs = dir(inputdir);
sub_dirs = sub_dirs(~startsWith({sub_dirs.name}, '.')); % for Mac PCs to exclude hidden files
sub_dirs = sub_dirs(~startsWith({sub_dirs.name}, 'preprocessed'));

%% Preprocess

eeglab nogui
set(groot, 'DefaultFigureVisible', 'off');
set(gcf, 'Visible', 'off');

errlog = []; % to capture errors. Output located in logfiles directory 
errcount = 0;

for sub = 1:size(sub_dirs,1)
   
    clearvars -except sub sub_dirs params inputdir outputdir errlog errcount 
    md = [];

    try
        %Load Data
        diary([outputdir '/logfiles/LogFile_Preprocessing_' sub_dirs(sub).name '_' char(datetime('now','Format','yyyyMMdd_HHmmss')) '.txt']);
        fprintf('\n---------------------------------------------\n')
        disp('Loading Data...');

        setFile = dir([fullfile(sub_dirs(sub).folder, sub_dirs(sub).name) '/eeg/*.set']);
        EEG = pop_loadset(fullfile(setFile.folder, setFile.name));
        fprintf("\n\nData Path: %s\n", fullfile(sub_dirs(sub).folder, sub_dirs(sub).name));
        fprintf("Recording selected: %s\n\n", EEG.filename);
        disp("Parameters Used")
        disp(params);
        md = params;
        if isempty(EEG.subject), EEG.subject = sub; end
        md.subject = EEG.subject;

        %Filter Data
        disp('Filtering Data...');
        EEG = pop_eegfiltnew(EEG, md.notch-2, md.notch+2,[],1); % Notch length 2/+2 around freq
        EEG = pop_eegfiltnew(EEG, md.hpfilter, 0); % High pass filter
        EEG = pop_eegfiltnew(EEG, 0, md.lpfilter); % Low pass filter

        % Detect Bad Channels
        disp('Checking Data for Electrical Bridges...')
        cmask = contains({EEG.chanlocs.labels}, {'MAST','VOG'}, 'IgnoreCase', true);
        [EB, ED] = eBridge(EEG, {EEG.chanlocs(cmask).labels}); % excluding MAST and VEOG
        fprintf('Bridged Channels: %s\n', strjoin({EEG.chanlocs(EB.Bridged.Indices).labels}, ' '));
        
        disp('Checking Data for Noisy Channels...')
        [~, noisyChans] = pop_rejchan(EEG, 'elec', find(~cmask), 'threshold', md.elecThresh, 'norm', 'on', 'measure', 'spec', 'freqrange', [md.hpfilter, md.lpfilter]); % automated method for detecting noisy channel
        fprintf('Channels with Abnormal Spectra: %s\n', strjoin({EEG.chanlocs(noisyChans).labels}, ' '));
        rejectChans = unique([EB.Bridged.Indices, noisyChans]);

        % Interpolate Channels
        disp('Interpolating Channels')
        if length(rejectChans) > round(EEG.nbchan*md.minChanKept/100) % If more then 15% of the channels are marked for rejection the script ignores and retains all. Warning indexed in md.chanNoiseIgnore
            if md.overrideChanRej == true
                fprintf("\nWARNING: More than 15 percent of the channels are marked as bad\n");
                md.chanNoiseIgnore = rejectChans;
                rejectChans = [];
            else
                error("Recording flagged as unusable due to too many CHANNELS being marked for rejection");
            end
        end
        md.chansRej = rejectChans;
        fprintf("\nInterpolating %d channels: %s\n", length(unique(rejectChans)), strjoin({EEG.chanlocs(rejectChans).labels}, ' '))
        if length(rejectChans) > 0
            EEG=eeg_interp(EEG, rejectChans);
        end

        % Rereference to average and add FCz back in
        disp('Re-referencing to average and adding in channel FCz...');
        rfchn = EEG.Reference_Channel;
        EEG.chanlocs(EEG.nbchan+1) = rfchn;
        if ~isfield(EEG.chanlocs, 'urchan') %for if field urchan is missing. 
            for i = 1:EEG.nbchan
                EEG.chanlocs(i).urchan = i;
            end
        end
        EEG.data(end+1, :) = 0; EEG.nbchan = EEG.nbchan + 1;
        EEG = eeg_checkset(EEG);

        % Re-reference to Average
        EEG = pop_reref(EEG, [], 'keepref', 'on', 'exclude', find(cmask)); %re-reference

        % Perform ICA for eyeblink removal
        disp('Running ICA...')
        EEG=pop_runica(EEG, 'pca',(length(find(~cmask)) - 1) - length(rejectChans), 'chanind', find(~cmask)); % perform ICA excluding mastoids and VOG
        EEG = iclabel(EEG); % label IC components
        eyeICs = EEG.etc.ic_classification.ICLabel.classifications(:,3);
        eyeICs = find(eyeICs > (md.threshICs/100))';
        fprintf('Rejected EYE Components: %s\n', strjoin(string(eyeICs), ', '));

        if md.verbose == true
            % remove any existing ICA images from previous runs. Prevents overlapping output
            existingICFiles = dir([outputdir '/ICAfiles/' EEG.subject '*']);
            if ~isempty(existingICFiles)
                for ef = 1:length(existingICFiles)
                    delete(fullfile(existingICFiles(ef).folder, existingICFiles(ef).name))
                end
            end

            % save images of rejected IC components for review
            for i = 1:length(eyeICs)
                EEG.reject.gcompreject(eyeICs(i)) = 1;
                pop_prop(EEG, 0, eyeICs(i), gcf, {'freqrange',[md.hpfilter md.lpfilter]});
                try
                    saveas(gcf,[outputdir '/ICAfiles/' EEG.subject '_EYEComponent_', num2str(eyeICs(i)) '.png']);
                catch % to handle other versions of EEGLAB. Bug detected from v2024 to v2025
                    exportapp(gcf,[outputdir '/ICAfiles/' EEG.subject '_EYEComponent_', num2str(eyeICs(i)) '.png']);
                end
                close(gcf);
            end
            
            try 
                pop_selectcomps(EEG, 1:35);
            catch % if the number of components returned is less than 35. Problematic.
                fprintf("\nWARNING Not enough IC components generated: %d\n", size(EEG.icawinv,2))
                pop_selectcomps(EEG, size(EEG.icawinv,2));
            end
            saveas(gcf,[outputdir '/ICAfiles/' EEG.subject '_ICAComps.png']);
            close(gcf);
        end

        % Remove IC components
        if ~isempty(eyeICs)
            EEG = pop_subcomp(EEG, eyeICs);
        else
            error("No EYE ICs detected. Eyeblinks likely still in recording. Visualize ICA output and update threshold in parameters");
        end
        md.eyeICs = eyeICs;

        % Epoch Data by Event Type
        disp('Epoching Data...')
        eventEvent = {EEG.event.Event};
        eventType = {EEG.event.type};
        emask = cellfun(@(x) strcmp(x, "Response"), eventEvent);
        eventNames_response = unique(eventType(emask));
        EEG = pop_epoch(EEG, eventNames_response, md.epowin, 'epochinfo', 'yes');

        % Exclude epochs
        disp("Removing epochs: First 15 practice trials...")
        disp('Removing epochs: TooSlowFeedback...')
        epoType = {EEG.epoch.eventEvent};
        tsfMask = cellfun(@(x) any(contains(string(x(~cellfun(@isempty, x))), 'TooSlowFeedback')), epoType); %remove epochs where response is too slow. Ignores empty values (there are some in the data)
        tsfEpos = find(tsfMask);
        md.eposRejTSF = tsfEpos;

        disp('Removing epochs: Spectral Outlier 30-50Hz...') %remove spectral outlier epochs
        [~, specoutlierEpos] = pop_rejspec(EEG, 1, 'elecrange', find(~cmask), 'threshold', [-50 50], 'freqlimits', [30 45], 'method', 'multitaper', 'eegplotreject', 0);
        
        rejepoIdx = unique([md.practiceTr, tsfEpos, specoutlierEpos]); %accounts for practice trials.

        if length(specoutlierEpos) >= floor(md.minRecLen/100 * EEG.trials)
            error("Recording flagged as unusable due to too many EPOCHS being marked for rejection (TooSlowFeedback or spectral outliers)");
        end

        rejEpochs = zeros(1, EEG.trials);
        rejEpochs(rejepoIdx) = 1;
        EEG = pop_rejepoch(EEG, rejEpochs, 0);
        md.eposRejSpec = specoutlierEpos;

        % Baseline removal not recommended. Contrast of incorrect-correct
        % should reduce baseline effects and https://www.nature.com/articles/s41598-023-27528-0
        % disp('Baseline Correcting Trials...')
        % EEG = pop_rmbase(EEG, md.blwin);

        % Extract trials 
        disp('Splitting trials by condition type...')
        trialKEY = cell2mat(md.trialDef(:, 2:3));

        for tr = 1:length(EEG.epoch) %find trial types in the data and seperate
            currTr = EEG.epoch(tr);
            currACC = cell2mat(currTr.eventACC);
            currCongru = cell2mat(currTr.eventCongruency);

            accuracyTr = unique(currACC(~isnan(currACC)));
            if length(accuracyTr) > 1; error("Trial has conflicting event accuracy types"); end
            congruencyTr = unique(currCongru(~isnan(currCongru)));
            if length(congruencyTr) > 1; error("Trial has conflicting event congruency types"); end

            rowIdx = find(trialKEY(:, 1) == accuracyTr & trialKEY(:, 2) == congruencyTr);
            md.trialDef{rowIdx,4}{end+1} = tr;

        end

        chans4ERN = find(ismember({EEG.chanlocs.labels}, md.chans4ERN)); %convert channel names to indices
        if length(chans4ERN) ~= length(md.chans4ERN)
            error("Not all channel names defined in params.chans4ERN were found in the data");
        end
        twinidx = find(EEG.times >= md.twinERN(1) & EEG.times <= md.twinERN(end)); %convert timewindow to EEG time indices

        dfData.subject = EEG.subject; dfERNperCond.subject = EEG.subject; dfERNdiff.subject = EEG.subject;

       disp('Computing ERN...') %extract the ERN/ERC per congruency condition
        for ttyp = 1:size(md.trialDef,1)
            fprintf('\nERN for condition %s computed from %d trials and %s channels\n', md.trialDef{ttyp,1}, length(md.trialDef{ttyp,4}), strjoin(md.chans4ERN, ' '));
            dfData.(md.trialDef{ttyp,1}) = EEG.data(:,:,cell2mat(md.trialDef{ttyp,4}));
            meanERP = mean(EEG.data(:,:,cell2mat(md.trialDef{ttyp,4})),3);
            dfData.([md.trialDef{ttyp,1} 'Avg_ERP']) = meanERP;

            if md.ERNmean == 0
                [pk, pkidx] = min(mean(meanERP(chans4ERN,twinidx),1)); %used min method instead of abs(findpeaks())
                dfERNperCond.([md.trialDef{ttyp,1} '_ERNtimestamp']) = EEG.times(twinidx(pkidx));

                if md.verbose == true
                    % plot peak
                    figure; hold on; grid on; %plot the ERN / ERC
                    plot(EEG.times, mean(meanERP(chans4ERN,:),1));
                    plot(EEG.times(twinidx(pkidx)), pk, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
                    xlabel('Time'); ylabel('Amplitude'); title([md.trialDef{ttyp,1} ' ERP: ERN/CRN in red']);
                    saveas(gcf, [outputdir '/ERPplots/' EEG.subject '_' md.trialDef{ttyp,1} '_ERPlot.png']);
                    hold off; close(gcf);
                end

            else % DEFAULT IS MEAN
                pk = mean(mean(meanERP(chans4ERN,twinidx),1)); %uses the mean voltage of the ERN time window
            end

            dfERNperCond.([md.trialDef{ttyp,1} '_ERN']) = pk;

            md.trialDef{ttyp,5} = pk;
        end
        
        % Extract the average ERP/ERC for ALL trials (sloppy coding..) 
        meanERPcorr = mean(EEG.data(:, :, cell2mat(horzcat(md.trialDef{find(trialKEY(:,1)),4}))),3); %correct
        meanERPincorr = mean(EEG.data(:, :, cell2mat(horzcat(md.trialDef{find(~trialKEY(:,1)),4}))),3); %incorrect
        dfData.('allcorrectAvg_ERP') = meanERPcorr;
        dfData.('allincorrectAvg_ERP') = meanERPincorr;

        if md.ERNmean == 0 %peak picking

            % For ALL correct trials
            [pk, pkidx] = min(mean(meanERPcorr(chans4ERN,twinidx),1)); %used min method instead of abs(findpeaks())
            dfERNperCond.('allcorrect_ERNtimestamp') = EEG.times(twinidx(pkidx));
            dfERNperCond.('allcorrect_ERN') = pk;

            % plot the ERC for all conditions
            if md.verbose == true
                disp('Saving ERP Images...')
                figure; hold on; grid on;
                plot(EEG.times, mean(meanERPcorr(chans4ERN,:),1));
                plot(EEG.times(twinidx(pkidx)), pk, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
                xlabel('Time'); ylabel('Amplitude'); title(['ALL Correct ERP: ERN/CRN in red']);
                saveas(gcf, [outputdir '/ERPplots/' EEG.subject '_ALLcorrect_ERPlot.png']);
                hold off;
            end

            % For ALL incorrect trials
            [pk, pkidx] = min(mean(meanERPincorr(chans4ERN,twinidx),1)); %used min method instead of abs(findpeaks())
            dfERNperCond.('allincorrect_ERNtimestamp') = EEG.times(twinidx(pkidx));
            dfERNperCond.('allincorrect_ERN') = pk;

            if md.verbose == true
                % plot the ERN for all conditions
                plot(EEG.times, mean(meanERPincorr(chans4ERN,:),1)); hold on;
                plot(EEG.times(twinidx(pkidx)), pk, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
                xlabel('Time'); ylabel('Amplitude'); title(['ALL incorrect ERP: ERN/CRN in red']);
                grid on; hold off;
                saveas(gcf, [outputdir '/ERPplots/' EEG.subject '_ALLincorrect_ERPlot.png']);
                close(gcf);
            end

        else % DEFAULT IS MEAN 
            pk = mean(mean(meanERPcorr(chans4ERN,twinidx),1)); %uses the mean voltage of the ERN time window
            dfERNperCond.('allcorrect_ERN') = pk;

            pk = mean(mean(meanERPincorr(chans4ERN,twinidx),1)); %uses the mean voltage of the ERN time window
            dfERNperCond.('allincorrect_ERN') = pk;

        end



        % Compute the difference ERN score
        dfERNdiff.ALL = dfERNperCond.allincorrect_ERN - dfERNperCond.allcorrect_ERN;
        tt = unique(trialKEY(:,2));
        for cond = 1:length(tt)
            row1 = find(trialKEY(:,1) == 0 & trialKEY(:,2) == tt(cond)); %incorrect
            row2 = find(trialKEY(:,1) == 1 & trialKEY(:,2) == tt(cond)); %correct

            dfERNdiff.([replace(md.trialDef{row2,1}, 'correct', 'DIFF')]) = md.trialDef{row1,5} - md.trialDef{row2,5};

        end

        % display output in command window
        md.trialDef
        dfERNdiff

        % Save results
        disp('Saving Data...') % save data
        pop_saveset(EEG, replace([outputdir '/' EEG.filename], '.set', '_PROCESSED.set'))
        writetable(struct2table(dfERNperCond), replace([outputdir '/Extrafiles/' EEG.filename], '.set', '_ERNperCondoutput.csv'));
        writetable(struct2table(dfERNdiff), replace([outputdir '/' EEG.filename], '.set', '_ERN.csv'));
        save(replace([outputdir '/Extrafiles/' EEG.filename], '.set', '_ERPdata.mat'), 'dfData')
        save(replace([outputdir '/Extrafiles/' EEG.filename], '.set', '_preprocINFO.mat'), 'md')
        
        clc

    catch err % for catching errors during batch run
        fprintf('ERROR CAUGHT: %s\n', EEG.filename);
        fprintf('ERROR Message: %s\n', err.message);
        fprintf('ERROR Identifier: %s\n', err.identifier);
        fprintf('ERROR Line#: %d\n', err.stack(end).line);
        disp("Skipping subject!");

        errcount = errcount + 1;
        errlog(errcount).subject = EEG.filename;
        errlog(errcount).identifier = err.identifier;
        errlog(errcount).linenum = err.stack(end).line;
        errlog(errcount).message = err.message;  
        
    end

    diary off
end

% save the error log 
if ~isempty(errlog)
    writetable(struct2table(errlog, 'AsArray', true), [outputdir '/logfiles/ERROR_LOG_' char(datetime('now')) '.csv']);
end

set(groot, 'DefaultFigureVisible', 'on');
set(gcf, 'Visible', 'on');
