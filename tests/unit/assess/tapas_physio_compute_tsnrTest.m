classdef tapas_physio_compute_tsnrTest < matlab.unittest.TestCase
    % End-to-end checks with tiny NIfTI data and actual SPM GLM estimation.
    properties
        Folder
        Model
        Y
    end
    methods (TestMethodSetup)
        function createFixture(testCase)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            folder = testCase.applyFixture(TemporaryFolderFixture);
            testCase.Folder = folder.Folder;
            oldDir = pwd;
            testCase.addTeardown(@() cd(oldDir));
            [testCase.Model, testCase.Y] = testCase.makeModel(-0.5, true, false);
        end
    end
    methods (Test)
        function corbinEqualsSpmMeanT(testCase)
            SPM = testCase.Model;
            SPM.xCon(3) = spm_FcUtil('Set', 'Mean', 'T', 'c', [1;0;0], SPM.xX.xKXs);
            SPM = spm_contrasts(SPM, 3);
            expected = spm_read_vols(SPM.xCon(3).Vspm);
            actual = tapas_physio_compute_tsnr_spm(SPM, NaN, [], true, false, 'corbin_spm_style');
            testCase.verifyEqual(actual(1:7), expected(1:7), 'AbsTol', 5e-5);
            testCase.verifyTrue(isnan(actual(8)));
        end
        function zhaiEqualsNativeResidualDefinition(testCase)
            SPM = testCase.Model;
            beta = (SPM.xX.W*SPM.xX.X) \ (SPM.xX.W*testCase.Y);
            expected = mean(testCase.Y,1)./std(testCase.Y-SPM.xX.X*beta,0,1);
            actual = tapas_physio_compute_tsnr_spm(SPM, NaN, [], true, false, 'zhai_afni_style');
            testCase.verifyEqual(reshape(actual(1:7),1,[]), expected(1:7), 'AbsTol', 1e-9);
        end
        function legacyDefaultIsUnchanged(testCase)
            implicit = tapas_physio_compute_tsnr_spm(testCase.Model, 2, [], true, true);
            explicit = tapas_physio_compute_tsnr_spm(testCase.Model, 2, [], true, true, 'kasper_2017_style');
            testCase.verifyEqual(explicit(1:7), implicit(1:7), 'AbsTol', 1e-10);
        end
        function educationalBaselineArtifact(testCase)
            [~,~,legacy] = tapas_physio_compute_tsnr_spm(testCase.Model, 2, 1, true, true);
            [~,~,corbin] = tapas_physio_compute_tsnr_spm(testCase.Model, 2, 1, true, false, 'corbin_spm_style');
            [~,~,zhai] = tapas_physio_compute_tsnr_spm(testCase.Model, 2, 1, true, false, 'zhai_afni_style');
            testCase.verifyEqual(100*(legacy(1)-1), -20.9470, 'AbsTol', 0.001);
            testCase.verifyEqual(100*(corbin(1)-1), 2.0488, 'AbsTol', 0.001);
            testCase.verifyGreaterThan(zhai(1), 1);
        end
        function legitimateCorbinLossWithBetterFit(testCase)
            [SPM, y] = testCase.makeModel(-0.2, true, false);
            x0 = SPM.xX.W*SPM.xX.X(:,1:2);
            x1 = SPM.xX.W*SPM.xX.X;
            yw = SPM.xX.W*y(:,1);
            rss0 = norm(yw-x0*(x0\yw))^2;
            rss1 = norm(yw-x1*(x1\yw))^2;
            [~,~,ratio] = tapas_physio_compute_tsnr_spm(SPM, 2, 1, true, false, 'corbin_spm_style');
            testCase.verifyLessThan(rss1, rss0);
            testCase.verifyEqual(100*(ratio(1)-1), -6.9205, 'AbsTol', 0.001);
        end
        function independentInterceptHasSqrtNRelation(testCase)
            SPM = testCase.makeModel(-0.5, false, false);
            zhai = tapas_physio_compute_tsnr_spm(SPM, 0, [], true, false, 'zhai_afni_style');
            corbin = tapas_physio_compute_tsnr_spm(SPM, 0, [], true, false, 'corbin_spm_style');
            testCase.verifyEqual(corbin(1:7), sqrt(8)*zhai(1:7), 'AbsTol', 1e-9);
        end
        function invertedContrastSelectsSameModel(testCase)
            SPM = testCase.Model;
            SPM.xCon(3) = spm_FcUtil('Set', 'All but motion', 'F', 'iX0', 2, SPM.xX.xKXs);
            a = tapas_physio_compute_tsnr_spm(SPM, 1, [], true, false, 'corbin_spm_style');
            b = tapas_physio_compute_tsnr_spm(SPM, 3, [], false, false, 'corbin_spm_style');
            testCase.verifyEqual(a(1:7), b(1:7), 'AbsTol', 1e-10);
        end
        function sessionMeansUseScanCountWeights(testCase)
            SPM = testCase.makeModel(-0.5, false, true);
            SPM.xCon(3) = spm_FcUtil('Set', 'Weighted mean', 'T', 'c', [3/8;5/8;0], SPM.xX.xKXs);
            SPM = spm_contrasts(SPM, 3);
            expected = spm_read_vols(SPM.xCon(3).Vspm);
            actual = tapas_physio_compute_tsnr_spm(SPM, NaN, [], true, false, 'corbin_spm_style');
            testCase.verifyEqual(actual(1:7), expected(1:7), 'AbsTol', 5e-5);
        end
        function pathsAndRatiosRemainMethodSpecific(testCase)
            [a, fileA, ratioA, fileRatio] = tapas_physio_compute_tsnr_spm( ...
                {fullfile(testCase.Model.swd,'SPM.mat')}, 2, 1, true, false, 'corbin_spm_style');
            [~, fileB] = tapas_physio_compute_tsnr_spm(testCase.Model, 2, [], true, false, 'zhai_afni_style');
            ref = tapas_physio_compute_tsnr_spm(testCase.Model, 1, [], true, false, 'corbin_spm_style');
            testCase.verifyEqual(ratioA(1:7), a(1:7)./ref(1:7), 'AbsTol', 1e-12);
            testCase.verifyNotEqual(fileA, fileB);
            testCase.verifyTrue(isfile(fileRatio));
            testCase.verifyTrue(contains(fileA, 'corbin_spm_style'));
        end
        function newMethodsDoNotModifySpm(testCase)
            before = load(fullfile(testCase.Model.swd,'SPM.mat'));
            tapas_physio_compute_tsnr_spm(testCase.Model, 2, 1, true, true, 'corbin_spm_style');
            after = load(fullfile(testCase.Model.swd,'SPM.mat'));
            testCase.verifyEqual(after, before);
            testCase.verifyEmpty(dir(fullfile(testCase.Model.swd,'Res_*.nii')));
        end
        function rejectWeightedDifference(testCase)
            SPM = testCase.Model;
            SPM.xCon(3) = spm_FcUtil('Set', 'Difference', 'F', 'c', [0;1;-1], SPM.xX.xKXs);
            testCase.verifyError(@() tapas_physio_compute_tsnr_spm( ...
                SPM, 3, [], true, false, 'zhai_afni_style'), 'tapas:physio:tsnr:Contrast');
        end
        function rejectInvalidContrastIndex(testCase)
            testCase.verifyError(@() tapas_physio_compute_tsnr_spm( ...
                testCase.Model, 1000, [], true, false, 'corbin_spm_style'), ...
                'tapas:physio:tsnr:ContrastIndex');
        end
        function rejectUnidentifiableMean(testCase)
            SPM = testCase.Model;
            SPM.xX.X(:,4) = SPM.xX.X(:,1);
            testCase.verifyError(@() tapas_physio_compute_tsnr_spm( ...
                SPM, NaN, [], true, false, 'corbin_spm_style'), ...
                'tapas:physio:tsnr:MeanNotEstimable');
        end
        function corbinWithHighPassEqualsSpm(testCase)
            SPM = testCase.makeModel(-0.5, true, false, true);
            SPM.xCon(3) = spm_FcUtil('Set', 'Mean', 'T', 'c', [1;0;0], SPM.xX.xKXs);
            SPM = spm_contrasts(SPM, 3);
            expected = spm_read_vols(SPM.xCon(3).Vspm);
            actual = tapas_physio_compute_tsnr_spm(SPM, NaN, [], true, false, 'corbin_spm_style');
            testCase.verifyEqual(actual(1:7), expected(1:7), 'AbsTol', 5e-5);
        end
        function zhaiWithHighPassMatchesExplicitDriftFit(testCase)
            [SPM,y] = testCase.makeModel(-0.5, true, false, true);
            X = [SPM.xX.X SPM.xX.W\SPM.xX.K.X0];
            beta = (SPM.xX.W*X)\(SPM.xX.W*y);
            expected = mean(y,1)./std(y-X*beta,0,1);
            actual = tapas_physio_compute_tsnr_spm(SPM, NaN, [], true, false, 'zhai_afni_style');
            testCase.verifyEqual(reshape(actual(1:7),1,[]), expected(1:7), 'AbsTol', 1e-9);
        end
        function gainsWrapperUsesMotionReference(testCase)
            physio = tapas_physio_new();
            [expected,~,expectedRatio] = tapas_physio_compute_tsnr_spm( ...
                testCase.Model, 2, 1, true, false, 'corbin_spm_style');
            [actual,files,ratio,ratioFiles] = tapas_physio_compute_tsnr_gains( ...
                physio, testCase.Model, 1, {'MotionPhys'}, 'corbin_spm_style');
            testCase.verifyEqual(actual{1}(1:7), expected(1:7), 'AbsTol', 1e-10);
            testCase.verifyEqual(ratio{1}(1:7), expectedRatio(1:7), 'AbsTol', 1e-10);
            testCase.verifyTrue(isfile(files{1}));
            testCase.verifyTrue(contains(ratioFiles{1}, 'MotionPhys_vs_Motion'));
        end
        function gainsWrapperAllowsNoRatio(testCase)
            physio = tapas_physio_new();
            expected = tapas_physio_compute_tsnr_spm( ...
                testCase.Model, 2, [], true, false, 'zhai_afni_style');
            [actual,files,ratio,ratioFiles] = tapas_physio_compute_tsnr_gains( ...
                physio, testCase.Model, [], {'MotionPhys'}, 'zhai_afni_style');
            testCase.verifyEqual(actual{1}(1:7), expected(1:7), 'AbsTol', 1e-10);
            testCase.verifyTrue(isfile(files{1}));
            testCase.verifyEmpty(ratio{1});
            testCase.verifyEmpty(ratioFiles{1});
        end
        function chunkedProcessingMatches(testCase)
            expected = tapas_physio_compute_tsnr_spm(testCase.Model, 2, [], true, false, 'zhai_afni_style');
            oldMax = spm_get_defaults('stats.maxmem');
            testCase.addTeardown(@() spm_get_defaults('stats.maxmem', oldMax));
            spm_get_defaults('stats.maxmem', 8*8*4);
            actual = tapas_physio_compute_tsnr_spm(testCase.Model, 2, [], true, false, 'zhai_afni_style');
            testCase.verifyEqual(actual(1:7), expected(1:7), 'AbsTol', 1e-9);
        end
    end
    methods (Access=private)
        function [SPM, y] = makeModel(testCase, effect, whiten, sessions, filtered)
            if nargin < 5, filtered = false; end
            folder = tempname(testCase.Folder);
            mkdir(folder);
            cd(folder);
            c = ones(8,1);
            m = [1;1;1;1;-1;-1;-1;-1];
            p = [1;1;-1;-1;1;1;-1;-1];
            e = [1;-1;1;-1;1;-1;1;-1];
            X = [c m p];
            y = (100*c+2*m+effect*p+e)*(1:8);
            W = eye(8);
            if whiten, W = W + 0.01*(c*p'+p*c')/8; end
            constants = 1;
            if sessions
                X = [double((1:8)'<=3) double((1:8)'>3) p];
                constants = [1 2];
            end
            for k = 1:8
                V = struct('fname',fullfile(folder,sprintf('input_%02d.nii',k)), ...
                    'dim',[2 2 2], 'dt',[64 0], 'mat',eye(4), 'pinfo',[1;0;0]);
                VY(k) = spm_write_vol(V,reshape(y(k,:),[2 2 2])); %#ok<AGROW>
            end
            V.fname = fullfile(folder,'input_mask.nii');
            mask = ones(2,2,2); mask(8)=0;
            VM = spm_write_vol(V,mask);
            SPM.swd = folder;
            SPM.xY.VY = VY;
            SPM.xX = struct('X',X, 'K',eye(8), 'W',W, 'iB',constants, ...
                'iC',setdiff(1:3,constants), 'iH',[], 'iG',[], ...
                'name',{{'constant','motion','phys'}});
            SPM.xVi.V = inv(W'*W);
            SPM.Sess = [];
            if filtered
                SPM.xX.K = spm_filter(struct('RT',1,'row',1:8,'HParam',8));
            end
            SPM.xM = struct('T',-Inf(8,1), 'TH',-Inf(8,1), 'I',0, 'VM',VM, 'xs',struct);
            SPM = spm_spm(SPM);
            SPM.xCon = spm_FcUtil('Set', 'Motion', 'F', 'c', diag([0 1 0]), SPM.xX.xKXs);
            SPM.xCon(2) = spm_FcUtil('Set', 'MotionPhys', 'F', 'c', diag([0 1 1]), SPM.xX.xKXs);
            save(fullfile(folder,'SPM.mat'),'SPM');
        end
    end
end
