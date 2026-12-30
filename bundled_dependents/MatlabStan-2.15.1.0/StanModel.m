% STANMODEL - Class defining a Stan model
%
%     obj = StanModel(varargin);
%
%     All inputs are passed in using name/value pairs. The name is a string
%     followed by the value (described below).
%     The order of the pairs does not matter, nor does the case.
%
%     The Stan model can be passed in three ways:
%     1) as a file (use the 'file' input)
%     2) as a Matlab string (use the 'model_code' input)
%     3) as a Matlab StanModel object (use the 'fit' input)
%
% ATTRIBUTES
%     file   - string, optional
%              The string passed is the filename containing the Stan model.
%     method - string, optional
%              {'sample' 'optimize' 'variational'}, default = 'sample'
%     model_code - string, optional
%              String, or cell array of strings containing Stan model.
%              Ignored if 'file' is passed in.
%     model_name - string, optional
%              Name of the model. default = 'anon_model' 
%              However, if 'file' is passed in, then the filename is used 
%              to name the model.
%     data   - struct
%              Data for Stan model. Fieldnames and associated values must 
%              correspond to Stan variable names values.
%     chains - scalar, optional, valid when method = 'sample'
%              Number of chains for . Default = 4
%     threads_per_chain - scalar or 'auto', optional
%              Within-chain threading level. Default = 1 (off).
%              integer >= 1 sets explicit threads per chain.
%              'auto' sets threads_per_chain = floor(available_cores/chains)
%              with a minimum of 1.
%     rebuild_for_threads - bool, optional
%              If true and threads_per_chain > 1, run CmdStan clean and
%              make build STAN_THREADS=true before recompiling model.
%              Default = false.
%     iter   - scalar, optional, valid when method = 'sample'
%              Number of iterations for each chain. Default = 1000
%     warmup - scalar, optional, valid when method = 'sample'
%              Number of warmup (aka burnin) iterations. Default = 1000
%     thin   - scalar, optional, valid when method = 'sample'
%              Period for saving samples. Default = 1
%     init   - scalar, struct or string, optional
%              0 initializes all to be zero on the unconstrained support
%              x scalar [-x,+x] uniform initial values
%              User-supplied initial values can either be supplied as a
%              string pointing to a Rdump file, or as a struct, with fields
%              corresponding to parameters to be initialized.
%              Default initializes parameters uniformly from (-2,+2)
%     seed   - scalar, optional
%              Random number generator seed. Default = round(sum(100*clock))
%              Note that this seed is different from Matlab's RNG seed, and
%              is only used to sample from Stan models. For multiple chains
%              each chain is seeded according to a deterministic function
%              of the provided seed to avoid dependency.
%     algorithm - string, optional
%              If method = 'sample', {'NUTS','HMC'}, default = 'NUTS'
%              If method = 'optimize', {'BFGS','NESTEROV' 'NEWTON'}, default = 'BFGS'
%              If method = 'variational', {'MEANFIELD','FULLRANK'}, default = 'MEANFIELD'
%     sample_file - string, optional
%              Name of file(s) where samples for all parameters are saved.
%              Default = 'output.csv'.
%     diagnostic_file % not done
%     verbose - bool, optional
%              Specifies whether output is piped to console. Default = false
%     refresh - scalar, optional
%              Number of iterations between reports of sampling progress.
%              Default = 100.
%     sig_figs - integer scalar from 1 to 18, optional
%              Number of significant digits CmdStan writes to its output
%              files. Default = [] (not passed, so the command line is
%              unchanged and CmdStan uses its own default, which depends
%              on its version: 6 significant digits in CmdStan 2.36.0 and
%              8 in CmdStan 2.38.0).
%     stan_home - string, optional
%              Parent directory of CmdStan installation.
%              Default = directory specified in +mstan/stan_home.m
%     working_dir - string, optional
%              Directory for reading/writing models/data.
%              Default = pwd
%     file_overwrite - bool, optional
%              Controls whether .stan files are automatically overwritten
%              when the model changes. Default = false
%              If false, a file dialog is opened when the model is changed
%              allowing the user to specify a different filename, or
%              manually overwrite the current.
%
% METHODS
%     set    - Set multiple properties (as name/value pairs)
%     compile - string
%              One of 'stanc' 'libstan.a' 'libstanc.a' 'print', which
%              compiles the corresponding elements of CmdStan.
%              Or 'model', which compiles the defined model. Default = 'model'
%     optimizing
%     sampling
%     help
%     stan_version - returns a vector [MAJOR MINOR PATCH] w/ Stan version
%     command - displays the Stan commandline parameters for current model
%     model_binary_path - returns the path to C++ binary for current model
%     copy - returns a shallow copy of the current model
%
% EXAMPLES
% 
%     $ Copyright (C) 2014 Brian Lau http://www.subcortex.net/ $
%     Released under the BSD license. The license and most recent version
%     of the code can be found on GitHub:
%     https://github.com/brian-lau/MatlabStan

% TODO
% unique filenames for outputs?
% expose remaining pystan parameters
% dump reader (to load data as struct)
% model definitions
% compile flags
% Windows
% x inits, still need test
% x fullfile warnings on 2012b
% o hash to unique names for data/inits
% o hash for binary doesn't make sense as dependent
% o unique names for inits & data

classdef StanModel < handle
   properties
      stan_home
      working_dir
   end
   properties(SetAccess = private)
      model_home = ''% url or path to .stan file
   end
   properties(Dependent = true)
      file = ''
      model_name
      model_code
      
      id 
      iter
      warmup
      thin
      seed

      algorithm
      control
      
      inc_warmup
      sample_file
      diagnostic_file
      refresh
      sig_figs
   end
   properties
      method
      init
      data
      chains
      threads_per_chain = 1
      rebuild_for_threads = false

      verbose
      file_overwrite
   end 
   properties(SetAccess = private, Dependent = true)
      checksum_stan
      checksum_binary
      command
   end
   properties(SetAccess = private, Hidden = true)
      params
      defaults
      validators
      
      file_
      model_name_
      build_receipt = struct([])
   end
   properties(SetAccess = protected)
      version = '0.7.0';
   end

   methods
      %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      %% Constructor      
      function self = StanModel(varargin)
         p = inputParser;
         p.KeepUnmatched = true;
         p.FunctionName = 'stan constructor';
         p.addParamValue('stan_home',mstan.stan_home);
         p.addParamValue('file','');
         p.addParamValue('model_name','anon_model');
         p.addParamValue('model_code',{});
         p.addParamValue('working_dir',pwd);
         p.addParamValue('method','sample',@(x) any(strcmp(x,...
            {'sample' 'optimize' 'variational' 'diagnose'})));
         p.addParamValue('chains',4);
         p.addParamValue('sample_file','',@ischar);
         p.addParamValue('verbose',false,@islogical);
         p.addParamValue('file_overwrite',false,@islogical);
         p.parse(varargin{:});

         self.verbose = p.Results.verbose;
         self.file_overwrite = p.Results.file_overwrite;
         self.stan_home = p.Results.stan_home;

         if ~exist('processManager')
            error('StanModel:constructor:MissingFunction',...
               'processManager (https://github.com/brian-lau/MatlabProcessManager) is required');
         end

         ver = self.stan_version();
         [self.defaults,self.validators] = mstan.stan_params(ver);
         self.params = self.defaults;         
         
         if isempty(p.Results.file)
            self.file = '';
            self.model_name = p.Results.model_name;
            self.model_code = p.Results.model_code;
         else
            self.file = p.Results.file;
         end
         self.working_dir = p.Results.working_dir;
         
         self.method = p.Results.method;
         self.chains = p.Results.chains;
         
         if isempty(p.Results.sample_file)
            self.sample_file = self.params.output.file;
         else
            self.sample_file = p.Results.sample_file;
            self.params.output.file = self.sample_file;
         end

         % pass remaining inputs to set()
         self.set(p.Unmatched);
      end
      %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

      function set(self,varargin)
         p = inputParser;
         p.KeepUnmatched= false;
         p.FunctionName = 'StanModel parameter setter';
         p.addParamValue('stan_home',self.stan_home);
         p.addParamValue('file',self.file);
         p.addParamValue('model_name',self.model_name);
         p.addParamValue('model_code',self.model_code);
         p.addParamValue('working_dir',self.working_dir);
         p.addParamValue('method',self.method);
         p.addParamValue('sample_file',self.sample_file);
         p.addParamValue('id',self.id);
         p.addParamValue('iter',self.iter);
         p.addParamValue('warmup',self.warmup);
         p.addParamValue('thin',self.thin);
         p.addParamValue('init',self.init);
         p.addParamValue('seed',self.seed);
         p.addParamValue('control',self.control);
         p.addParamValue('chains',self.chains);
         p.addParamValue('inc_warmup',self.inc_warmup);
         p.addParamValue('data',[]);
         p.addParamValue('verbose',self.verbose);
         p.addParamValue('file_overwrite',self.file_overwrite);
         p.addParamValue('refresh',self.refresh);
         p.addParamValue('sig_figs',self.sig_figs);
         p.addParamValue('threads_per_chain',self.threads_per_chain,...
            @(x) (isnumeric(x) && isscalar(x) && (x >= 1)) || ...
            (ischar(x) && strcmpi(strtrim(x),'auto')) || ...
            (isa(x,'string') && isscalar(x) && strcmpi(strtrim(char(x)),'auto')));
         p.addParamValue('rebuild_for_threads',self.rebuild_for_threads,...
            @(x) islogical(x) && isscalar(x));
         p.parse(varargin{:});

         self.verbose = p.Results.verbose;
         self.file_overwrite = p.Results.file_overwrite;
         self.stan_home = p.Results.stan_home;
         if isempty(p.Results.file)
            self.model_name = p.Results.model_name;
            self.model_code = p.Results.model_code;
         else
            % Update only if we are not pointing to the same file
            if ~strcmp(fullfile(self.model_home,self.file),self.model_path)
               self.file = p.Results.file;
            end
         end
         self.working_dir = p.Results.working_dir;
         
         self.method = p.Results.method;
         self.chains = p.Results.chains;
         
         if isempty(p.Results.sample_file)
            self.sample_file = self.params.output.file;
         else
            self.sample_file = p.Results.sample_file;
            self.params.output.file = self.sample_file;
         end
         self.id = p.Results.id;
         self.iter = p.Results.iter;
         self.warmup = p.Results.warmup;
         self.thin = p.Results.thin;
         self.init = p.Results.init;
         self.seed = p.Results.seed;
         self.control = p.Results.control;
         self.chains = p.Results.chains;
         self.inc_warmup = p.Results.inc_warmup;
         self.data = p.Results.data;
         self.refresh = p.Results.refresh;
         self.sig_figs = p.Results.sig_figs;
         threads_opt = p.Results.threads_per_chain;
         if isa(threads_opt,'string')
            threads_opt = char(threads_opt);
         end
         if ischar(threads_opt)
            self.threads_per_chain = 'auto';
         else
            self.threads_per_chain = max(1,round(threads_opt));
         end
         self.rebuild_for_threads = p.Results.rebuild_for_threads;
         
         % Keep CmdStan runtime args in sync with threading settings.
         self.configure_threading_params(false);
      end
      
      function set.stan_home(self,d)
         if isstring(d) && isscalar(d), d = char(d); end
         if ~ischar(d) || isempty(d) || ~isrow(d) || ~java.io.File(d).isAbsolute() || ~isfolder(d)
            error('StanModel:stan_home:InputFormat','Select the pinned CmdStan installation by its absolute path.');
         end
         self.stan_home = char(java.io.File(d).getCanonicalPath());
      end

      function set.file(self,fname)
         if isempty(fname)
            self.update_model('file','');
         elseif ischar(fname)
            [path,name,ext] = fileparts(fname);
            if isempty(path)
               fname = fullfile(pwd,fname);
            end
            if ~exist(fname,'file')
               error('StanModel:file:NoFile','File does not exist');
            end
            self.update_model('file',fname);
         else
            %error('StanModel:file:InputFormat','file must be a string');
         end  
      end
      
      function file = get.file(self)
         file = self.file_;
      end
      
      function select_file(self)
         [name,path] = uigetfile('*.stan','Name stan model');
         self.update_model('file',fullfile(path,name));
      end
 
      function set.model_name(self,model_name)
         if ischar(model_name) && (numel(model_name)>0)
            if isempty(self.file)
               self.model_name_ = model_name;
            else
               self.update_model('model_name',model_name);
            end
            
         else
            error('stan:model_name:InputFormat',...
               'model_name should be a non-empty string');
         end
      end
            
      function model_name = get.model_name(self)
         model_name = self.model_name_;
      end
      
      function path = model_path(self)
         path = fullfile(self.model_home,[self.model_name '.stan']);
      end
      
      function binary_path = model_binary_path(self)
         if ispc % FIXME is this necessary in Stan 2.1?
            binary_path = fullfile(self.model_home,[self.model_name '.exe']);
         else
            binary_path = fullfile(self.model_home,self.model_name);
         end
      end
      
      function bool = is_compiled(self)
         bool = false;
         if isempty(self.build_receipt), return; end
         try
            now = mstan.model_fingerprint(self.model_path,self.model_binary_path);
            bool = isequal(now,self.build_receipt);
         catch
            % Incomplete, unreadable or substituted artifacts are not usable.
         end
      end

      function chk = get.checksum_stan(self)
         if exist(self.model_path,'file')
            chk = mstan.DataHash(self.model_path,struct('Input','file'));
         else
            chk = '';
         end
      end
      
      function chk = get.checksum_binary(self)
         if exist(self.model_binary_path,'file')
            chk = mstan.DataHash(self.model_binary_path,struct('Input','file'));
         else
            chk = '';
         end
      end      
      
      function set.model_code(self,model)
         if isempty(model)
            return;
         end
         if ischar(model)
            % Convert a char array into a cell array of strings split by line
            model = regexp(model,'(\r\n|\n|\r)','split')';
         end
         temp = strtrim(model);
         if any(strncmp('data',temp,4)) ...
               || any(strncmp('parameters',temp,10))...
               || any(strncmp('model',temp,5))
            self.update_model('model_code',model);
         else
            error('StanModel:model_code:InputFormat',...
               'does not look like a stan model');
         end
      end
      
      function model_code = get.model_code(self)
         if isempty(self.file_)%isempty(self.model_home)
            model_code = {};
         else
            % Always reread file? Or checksum? or listen for property change?
            % TODO: AbortSet should fix this
            model_code = mstan.read_lines(fullfile(self.model_home,self.file));
         end
      end
      
      function set.model_home(self,d)
         if isempty(d)
            self.model_home = pwd;
         elseif isdir(d)
            [~,fa] = fileattrib(d);
            if fa.UserWrite && fa.UserExecute
               self.model_home = fa.Name;
            else
               error('StanModel:model_home:NoWritePermission',... 
                  'Must be able to write and execute in model_home');
            end
         else
            error('StanModel:model_home:InputFormat',... 
               'model_home must be a directory');
         end
      end
      
      function set.working_dir(self,d)
         if isdir(d)
            [~,fa] = fileattrib(d);
            if fa.directory && fa.UserWrite && fa.UserRead
               self.working_dir = fa.Name;
            else
               self.working_dir = tempdir;
            end
         else
            error('StanModel:working_dir:InputFormat',...
               'working_dir must be a directory');
         end
      end
      
      function set.chains(self,n_chains)
         n_processors = java.lang.Runtime.getRuntime.availableProcessors;
         if n_chains < 1
            fprintf('Setting # of chains = 1\n');
            n_chains = 1;
         elseif n_chains > n_processors
            warning('stan:chains:InputFormat','# of chains > # of cores.');
         end
         self.chains = round(n_chains);
      end
      
      function set.refresh(self,refresh)
         validateattributes(refresh,self.validators.output.refresh{1},...
            self.validators.output.refresh{2})
         self.params.output.refresh = refresh;
      end
      
      function refresh = get.refresh(self)
         refresh = self.params.output.refresh;
      end
      
      function set.sig_figs(self,sig_figs)
         % Optional CmdStan output argument (PsyRAT patch). The field exists
         % in params.output only while a value is requested, so a model that
         % never asks for it builds exactly the command line it built before
         % this setting existed.
         if isempty(sig_figs)
            if isfield(self.params.output,'sig_figs')
               self.params.output = rmfield(self.params.output,'sig_figs');
            end
            return;
         end
         if ~(isnumeric(sig_figs) && isscalar(sig_figs) && isfinite(sig_figs) ...
               && sig_figs == fix(sig_figs) && sig_figs >= 1 && sig_figs <= 18)
            error('StanModel:sig_figs:InputFormat',...
               'sig_figs must be an integer from 1 to 18, or empty to leave it unset.');
         end
         self.params.output.sig_figs = double(sig_figs);
      end
      
      function sig_figs = get.sig_figs(self)
         if isfield(self.params.output,'sig_figs')
            sig_figs = self.params.output.sig_figs;
         else
            sig_figs = [];
         end
      end
      
      function set.id(self,id)
         validateattributes(id,self.validators.id{1},self.validators.id{2})
         self.params.id = id;
      end
      
      function id = get.id(self)
         id = self.params.id;
      end
            
      function set.iter(self,iter)
         validateattributes(iter,self.validators.sample.num_samples{1},...
            self.validators.sample.num_samples{2})
         self.params.sample.num_samples = iter;
      end
      
      function iter = get.iter(self)
         iter = self.params.sample.num_samples;
      end
      
      function set.warmup(self,warmup)
         validateattributes(warmup,self.validators.sample.num_warmup{1},...
            self.validators.sample.num_warmup{2})
         self.params.sample.num_warmup = warmup;
      end
      
      function warmup = get.warmup(self)
         warmup = self.params.sample.num_warmup;
      end
      
      function set.thin(self,thin)
         validateattributes(thin,self.validators.sample.thin{1},...
            self.validators.sample.thin{2})
         self.params.sample.thin = thin;
      end
      
      function thin = get.thin(self)
         thin = self.params.sample.thin;
      end
      
      function set.init(self,init)
         if isstruct(init) || isa(init,'containers.Map')
            % FIXME: how to contruct filename? also for data
            fname = fullfile(self.working_dir,'temp.init.R');
            mstan.rdump(fname,init);
            self.init = init;
            self.params.init = fname;
         elseif ischar(init)
            if exist(init,'file') %% FIXME: exist checks in entire Matlabpath
               % sampling() copies the model and re-applies this setter.
               % CmdStan can also start from a different working directory.
               [ok,info] = fileattrib(init);
               if ~ok, error('StanModel:init:FileNotFound','Cannot resolve init file'); end
               self.init = info.Name;
               self.params.init = info.Name;
            else
               error('StanModel:init:FileNotFound','init file not found');
            end
         else
            if isempty(init)
               self.init = self.defaults.init;
               self.params.init = self.defaults.init;
            else
               validateattributes(init,self.validators.init{1},...
                  self.validators.init{2})
               self.init = init;
               self.params.init = init;
            end
         end
      end
      
      function set.seed(self,seed)
         validateattributes(seed,self.validators.random.seed{1},...
            self.validators.random.seed{2})
         if seed < 0
            self.params.random.seed = round(sum(100*clock));
         else
            self.params.random.seed = seed;
         end
      end
      
      function seed = get.seed(self)
         seed = self.params.random.seed;
      end
      
      function set.algorithm(self,algorithm)
         algorithm = lower(algorithm);
         switch lower(self.method)
            case 'optimize'
               if any(strcmp(self.validators.optimize.algorithm,algorithm))
                  self.params.optimize.algorithm = algorithm;
               else
                  error('StanModel:algorithm:InputFormat',...
                     'Unknown algorithm for optimizer');
               end
            case 'sample'
               if strcmp(algorithm,'hmc')
                  algorithm = 'static';
               end
               if any(strcmp(self.validators.sample.hmc.engine,algorithm))
                  self.params.sample.hmc.engine = algorithm;
               else
                  error('StanModel:algorithm:InputFormat',...
                     'Unknown algorithm for sampler');
               end
            case 'variational'
               if any(strcmp(self.validators.variational.algorithm,algorithm))
                  self.params.variational.algorithm = algorithm;
               else
                  error('StanModel:algorithm:InputFormat',...
                     'Unknown algorithm for variational inference');
               end
         end
      end
      
      function algorithm = get.algorithm(self)
         switch lower(self.method)
            case 'optimize'
               algorithm = self.params.optimize.algorithm;
            case 'sample'
               algorithm = [self.params.sample.algorithm ':' ...
                  self.params.sample.hmc.engine];
            case 'variational'
               algorithm = self.params.variational.algorithm;
         end
      end
      
      function set.control(self,control)
         if ~isempty(control)
            assert(isstruct(control),'StanModel:control:InputFormat',...
               'control must be a structure');
            fn = fieldnames(control);
            for i = 1:numel(fn)
               switch lower(fn{i})
                  case {'engaged' 'adapt_engaged'}
                     set_adapt_engaged(self,control.(fn{i}));
                  case {'gamma' 'adapt_gamma'}
                     set_adapt_gamma(self,control.(fn{i}));
                  case {'delta' 'adapt_delta'}
                     set_adapt_delta(self,control.(fn{i}));
                  case {'kappa' 'adapt_kappa'}
                     set_adapt_kappa(self,control.(fn{i}));
                  case {'t0' 'adapt_t0'}
                     set_adapt_t0(self,control.(fn{i}));
                  case {'init_buffer' 'adapt_init_buffer'}
                     set_adapt_init_buffer(self,control.(fn{i}));
                  case {'term_buffer' 'adapt_term_buffer'}
                     set_adapt_term_buffer(self,control.(fn{i}));
                  case {'window' 'adapt_window'}
                     set_adapt_window(self,control.(fn{i}));
                  case {'metric' 'hmc_metric'}
                     set_hmc_metric(self,control.(fn{i}));
                  case {'stepsize' 'hmc_stepsize'}
                     set_hmc_stepsize(self,control.(fn{i}));
                  case {'stepsize_jitter' 'hmc_stepsize_jitter'}
                     set_hmc_stepsize_jitter(self,control.(fn{i}));
                  case {'max_treedepth' 'max_depth'}
                     set_nuts_max_depth(self,control.(fn{i}));
                  otherwise
                     fprintf('%s is not an adapt or hmc parameter\n',fn{i});
               end
            end
         end
      end
      
      function control = get.control(self)
         switch lower(self.method)
            case 'optimize'
               control = [];
            case 'sample'
               control = self.params.sample.adapt;
               if strncmp(self.algorithm,'hmc',3)
                  control.metric = self.params.sample.hmc.metric;
                  control.stepsize = self.params.sample.hmc.stepsize;
                  control.stepsize_jitter = self.params.sample.hmc.stepsize_jitter;
                  control.max_treedepth = self.params.sample.hmc.nuts.max_depth;
               end
            case 'variational'
               control = [];
         end
      end
      
      function set.diagnostic_file(self,name)
         if ischar(name)
            self.params.output.diagnostic_file = name;
         end
      end
      
      function name = get.diagnostic_file(self)
         name = self.params.output.diagnostic_file;
      end
      
      function set.sample_file(self,name)
         if ischar(name)
            self.params.output.file = name;
         end
      end
      
      function name = get.sample_file(self)
         name = self.params.output.file;
      end
      
      function set.inc_warmup(self,bool)
         validateattributes(bool,self.validators.sample.save_warmup{1},...
            self.validators.sample.save_warmup{2})
         self.params.sample.save_warmup = bool;
      end
      
      function bool = get.inc_warmup(self)
         bool = self.params.sample.save_warmup;
      end
      
      function set.data(self,d)
         if isstruct(d) || isa(d,'containers.Map') || isa(d,'RData')
            % FIXME: how to contruct filename?
            fname = fullfile(self.working_dir,'temp.data.R');
            if isa(d,'RData')
               rdump(d,fname);
            else
               mstan.rdump(fname,d);
            end               
            self.data = d;
            self.params.data.file = fname;
         elseif ischar(d)
            if exist(d,'file')
               % TODO: read data into struct... what a mess...
               % self.data = dump2struct()
               self.data = 'from file';
               self.params.data.file = d;
            else
               %error('StanModel:data:FileNotFound','data file not found');
            end
         else
            %error('StanModel:data:InputFormat','not done');
         end
      end            
            
      function command = get.command(self)
         command = {[self.model_binary_path ' ']};
         str = mstan.parse_stan_params(self.params,self.method);
         command = cat(1,command,str);
      end
      
      function fit = sampling(self,varargin)
         if nargout == 0
            error('StanModel:sampling:OutputFormat',...
               'Need to assign the fit to a variable');
         end
         self.set(varargin{:});
         self.method = 'sample';
         threads = self.configure_threading_params(true);
         self.ensure_model_compiled(threads);
         thread_env_cleanup = self.configure_threading_env(threads); %#ok<NASGU>
         
         if self.verbose
            fprintf('Stan is sampling with %g chains...\n',self.chains);
         end
         chain_id = 1:self.chains; % TODO chain_id parameter?
         [~,name,ext] = fileparts(self.sample_file);
         base_name = self.sample_file;
         base_id = self.id;
         for i = 1:self.chains
            sample_file{i} = [name '-' num2str(chain_id(i)) ext];
            self.sample_file = sample_file{i};
            % Stan automatically uses the id to advance its RNG. Note that
            % Stan id defaults to 0, although you cannot actually pass this
            % in as a valid value.
            self.id = base_id + chain_id(i) - 1;
            p(i) = processManager('id',sample_file{i},...
                               'command',self.child_model_command(),...
                               'workingDir',self.working_dir,...
                               'wrap',100,...
                               'keepStdout',true,...
                               'pollInterval',1,...
                               'printStdout',self.verbose,...
                               'autoStart',false);
         end
         self.sample_file = base_name;
         self.id = base_id;
         
         fit = StanFit('model',copy(self),'processes',p,...
                       'output_file',cellfun(@(x) fullfile(self.working_dir,x),sample_file,'uni',0),...
                       'verbose',self.verbose);
         self.check_dispatch();
         p.start();
         clear thread_env_cleanup;
      end
      
      function fit = optimizing(self,varargin)
         if nargout == 0
            error('StanModel:optimizing:OutputFormat',...
               'Need to assign the fit to a variable');
         end
         self.set(varargin{:});
         self.method = 'optimize';
         threads = self.configure_threading_params(true);
         self.ensure_model_compiled(threads);
         thread_env_cleanup = self.configure_threading_env(threads); %#ok<NASGU>
         
         if self.verbose
            fprintf('Stan is optimizing ...\n');
         end
         
         p = processManager('id',self.sample_file,...
                            'command',self.child_model_command(),...
                            'workingDir',self.working_dir,...
                            'wrap',100,...
                            'keepStdout',true,...
                            'pollInterval',1,...
                            'printStdout',self.verbose,...
                            'autoStart',false);

         fit = StanFit('model',copy(self),'processes',p,...
                       'output_file',{fullfile(self.working_dir,self.sample_file)},...
                       'verbose',self.verbose);
         self.check_dispatch();
         p.start();
         clear thread_env_cleanup;
      end
      
      function fit = vb(self,varargin)
         if nargout == 0
            error('StanModel:vb:OutputFormat',...
               'Need to assign the fit to a variable');
         end
         self.set(varargin{:});
         self.method = 'variational';
         threads = self.configure_threading_params(true);
         self.ensure_model_compiled(threads);
         thread_env_cleanup = self.configure_threading_env(threads); %#ok<NASGU>
         
         if self.verbose
            fprintf('Stan is performing variational inference ...\n');
         end
         
         p = processManager('id',self.sample_file,...
                            'command',self.child_model_command(),...
                            'workingDir',self.working_dir,...
                            'wrap',100,...
                            'keepStdout',true,...
                            'pollInterval',1,...
                            'printStdout',self.verbose,...
                            'autoStart',false);

         fit = StanFit('model',copy(self),'processes',p,...
                       'output_file',{fullfile(self.working_dir,self.sample_file)},...
                       'verbose',self.verbose);
         self.check_dispatch();
         p.start();
         clear thread_env_cleanup;
      end
      
      function diagnose(self)
         error('not done');
      end
      
      function ver = stan_version(self)
         [home,v,~,why] = mstan.stan_home();
         if isempty(home) || ~strcmp(home,self.stan_home) || ~strcmp(v,'2.40.0')
            error('StanModel:wrongInstallation','Select the same verified CmdStan 2.40.0 root throughout. %s',why);
         end
         ver = [2 40 0];
      end

      function help(self,str)
         self.check_dispatch();
         command = [self.model_binary_path ' ' str ' help'];
         topic = regexp(str,'[^ \t\n\r\f]+','match');
         command = mstan.cmdstan_child_command(command,[{self.model_binary_path} topic {'help'}]);
         p = processManager('id','stan help','command',command,...
                            'workingDir',self.model_home,...
                            'wrap',100,...
                            'keepStdout',true,...
                            'printStdout',false);
         p.block(0.05);
         if p.exitValue == 0
            % Trim off the boilerplate
            ind = find(strncmp('Usage: ',p.stdout,7));
            fprintf('%s\n',p.stdout{1:ind-1});
         else
            fprintf('%s\n',p.stdout{:});
         end
      end
      
      function compile(self,target,flags)
         if nargin < 2
            target = 'model';
         end
         if nargin < 3
            flags = {};
         end
         
         if ischar(flags)
            flags = {flags};
         elseif isa(flags,'string')
            flags = cellstr(flags);
         elseif isempty(flags)
            flags = {};
         end
         assert(iscell(flags),'StanModel:compile:InputFormat',...
            'flags must be a char or cell array of chars');
         
         if any(strcmp({'stanc' 'libstan.a' 'libstanc.a' 'print'},target))
            % FIXME: does Stan on windows use / or \?
            command = ['make bin/' target];
            linuxArgs = {'make',['bin/' target]};
            printStderr = false;
         elseif strcmp(target,'model')
            self.build_receipt = struct([]);
            self.stan_version();
            source = self.model_path;
            mstan.assert_fresh_target(source,false);
            initial = psyrat_hash_file(source);
            % Make may remove an intermediate .hpp. Request it explicitly
            % alongside the binary so that we can inspect it before dispatch.
            header = fullfile(self.model_home,[self.model_name '.hpp']);
            if ispc
               command = ['make ' strrep(self.model_binary_path,'\','/')];
            else
               command = ['make ' self.model_binary_path];
            end
            command = [command ' ' strrep(header,'\','/')];
            linuxArgs = {'make',self.model_binary_path,header};
            printStderr = and(true,self.verbose);
         else
            error('Unknown target');
         end
         
         for i = 1:numel(flags)
            if ~isempty(flags{i})
               command = [command ' ' flags{i}];
               linuxArgs = [linuxArgs regexp(flags{i},'[^ \t\n\r\f]+','match')]; %#ok<AGROW>
            end
         end

         p = processManager('id','compile',...
                            'command',mstan.cmdstan_child_command(command,linuxArgs),...
                            'workingDir',self.stan_home,...
                            'keepStdout',true,...
                            'keepStderr',true,...
                            'printStderr',printStderr,...
                            'printStdout',self.verbose);
         p.block(0.05);
         if p.exitValue ~= 0
            fprintf('Compile failed with exit value: %g\n',p.exitValue);
            error('StanModel:compile:failure','%s\n',p.stderr{:});
         end
         if strcmp(target,'model')
            self.stan_version();
            receipt = mstan.model_fingerprint(source,self.model_binary_path);
            if ~strcmp(receipt.sha256{1},initial)
               error('StanModel:changedSource','Stan source changed during compilation.');
            end
            generated = fileread(header);
            mstan.check_model_version(generated);
            % ProcessManager's timer can miss the entire output of a fast
            % info command. Wait for this bounded probe, then read to EOF.
            argv = mstan.cmdstan_child_argv({self.model_binary_path,'info'});
            builder = java.lang.ProcessBuilder(argv);
            builder.directory(java.io.File(self.stan_home));
            builder.redirectErrorStream(true);
            probe = builder.start();
            stop = onCleanup(@() probe.destroy()); %#ok<NASGU>
            seconds = javaMethod('valueOf','java.util.concurrent.TimeUnit','SECONDS');
            if ~probe.waitFor(int64(10),seconds)
               probe.destroyForcibly();
               error('StanModel:versionProbe','The model version probe timed out.');
            end
            output = java.util.Scanner(probe.getInputStream());
            closeOutput = onCleanup(@() output.close()); %#ok<NASGU>
            output.useDelimiter('\A');
            if probe.exitValue() ~= 0 || ~output.hasNext()
               error('StanModel:versionProbe','The new model did not return its backend version.');
            end
            mstan.check_model_version(generated,char(output.next()));
            if ~isequal(receipt,mstan.model_fingerprint(source,self.model_binary_path))
               error('StanModel:changedArtifact','Model build changed during its version probe.');
            end
            self.build_receipt = receipt;
         end
      end

%       function disp(self)
% 
%       end

      function new = copy(self)
         % Shallow copy handle object
         %http://www.mathworks.com/matlabcentral/newsreader/view_thread/257925
         meta = metaclass(self);
         props = cellfun(@(x) x.Name,meta.Properties,'uni',0);
         
         new = eval(class(self));
         warning off MATLAB:structOnObject
         S = struct(self);
         warning on MATLAB:structOnObject
         for i=1:length(props)
            % Do not copy Transient or Dependent Properties
            if meta.Properties{i}.Transient || meta.Properties{i}.Dependent
               continue;
            end
            new.(props{i}) = S.(props{i});
         end
      end
   end
   
   methods(Access = private)
      function threads = resolve_threads_per_chain(self,warn_user)
         if nargin < 2
            warn_user = false;
         end
         
         n_processors = java.lang.Runtime.getRuntime.availableProcessors;
         n_chains = max(1,round(self.chains));
         if ischar(self.threads_per_chain)
            if strcmpi(strtrim(self.threads_per_chain),'auto')
               threads = max(1,floor(n_processors / n_chains));
               if warn_user && (threads == 1)
                  warning('stan:threads_per_chain:auto',...
                     ['threads_per_chain=''auto'' resolved to 1 (no within-chain ' ...
                      'parallelization) based on chains and available cores.']);
               end
            else
               error('StanModel:threads_per_chain:InputFormat',...
                  'threads_per_chain must be >=1 or ''auto''');
            end
         else
            threads = max(1,round(self.threads_per_chain));
         end
         
         if warn_user && (threads > 1) && (n_chains * threads > n_processors)
            warning('stan:threads_per_chain:oversubscribe',...
               ['chains * threads_per_chain exceeds available cores. ',...
                'This may oversubscribe the CPU and reduce performance.']);
         end
      end
      
      function threads = configure_threading_params(self,warn_user)
         if nargin < 2
            warn_user = false;
         end
         
         threads = self.resolve_threads_per_chain(warn_user);
         if self.is_stan_version_at_least([2 28 0]) && (threads > 1)
            self.params.num_threads = threads;
         else
            if isfield(self.params,'num_threads')
               self.params = rmfield(self.params,'num_threads');
            end
         end
      end
      
      function cleanupObj = configure_threading_env(self,threads)
         cleanupObj = [];
         if threads <= 1
            return;
         end
         
         if self.is_stan_version_at_least([2 28 0])
            return;
         end
         
         old_threads = getenv('STAN_NUM_THREADS');
         setenv('STAN_NUM_THREADS',num2str(threads));
         cleanupObj = onCleanup(@() setenv('STAN_NUM_THREADS',old_threads));
      end
      
      function ensure_model_compiled(self,threads)
         if threads > 1
            if self.rebuild_for_threads
               self.clean_for_threading();
               self.build_for_threading();
            end
            if self.verbose
               fprintf('Compiling model with STAN_THREADS=true ...\n');
            end
            self.compile('model',{'STAN_THREADS=true'});
         else
            self.compile();
         end
      end

      function check_dispatch(self)
         self.stan_version();
         if ~self.is_compiled()
            error('StanModel:changedArtifact','A verified fresh model is required before dispatch.');
         end
      end

      function command = child_model_command(self)
         args = self.command;
         % The parameter renderer adds one separator after each argument.
         % Preserve spaces inside a Linux path or parameter value.
         linuxArgs = cellfun(@(arg) arg(1:end-1),args,'UniformOutput',false);
         command = mstan.cmdstan_child_command(sprintf('%s',args{:}),linuxArgs);
      end

      function clean_for_threading(self)
         clean_targets = {'clean-all','clean'};
         for i = 1:numel(clean_targets)
            command = ['make ' clean_targets{i}];
            p = processManager('id',['clean-' clean_targets{i}],...
                               'command',mstan.cmdstan_child_command(command),...
                               'workingDir',self.stan_home,...
                               'keepStdout',true,...
                               'keepStderr',true,...
                               'printStderr',self.verbose,...
                               'printStdout',self.verbose);
            p.block(0.05);
            if p.exitValue == 0
               return;
            end
         end
         warning('StanModel:compile:clean_failed',...
            'Unable to run make clean-all/clean before threaded compile.');
      end
      
      function build_for_threading(self)
         command = 'make build STAN_THREADS=true';
         p = processManager('id','build-threading',...
                            'command',mstan.cmdstan_child_command(command),...
                            'workingDir',self.stan_home,...
                            'keepStdout',true,...
                            'keepStderr',true,...
                            'printStderr',self.verbose,...
                            'printStdout',self.verbose);
         p.block(0.05);
         if p.exitValue ~= 0
            warning('StanModel:compile:build_failed',...
               'Threaded toolchain build failed; continuing to model compile.');
         end
      end
      
      function bool = is_stan_version_at_least(self,req)
         if ischar(req)
            req = cellfun(@str2num,regexp(req,'\.','split'));
         end
         ver = self.stan_version;
         assert((numel(ver) == 3) && (numel(req) == 3),...
            'StanModel:version:InputFormat',...
            'Versions should be MAJOR.MINOR.PATCH');
         
         bool = false;
         for i = 1:3
            if ver(i) > req(i)
               bool = true;
               return;
            elseif ver(i) < req(i)
               bool = false;
               return;
            end
         end
         bool = true;
      end
      
      function set_adapt_engaged(self,bool)
         validateattributes(bool,self.validators.sample.adapt.engaged{1},...
            self.validators.sample.adapt.engaged{2})
         self.params.sample.adapt.engaged = bool;
      end
      
      function set_adapt_gamma(self,val)
         validateattributes(val,self.validators.sample.adapt.gamma{1},...
            self.validators.sample.adapt.gamma{2})
         self.params.sample.adapt.gamma = val;
      end
            
      function set_adapt_delta(self,val)
         validateattributes(val,self.validators.sample.adapt.delta{1},...
            self.validators.sample.adapt.delta{2})
         self.params.sample.adapt.delta = val;
      end
            
      function set_adapt_kappa(self,val)
         validateattributes(val,self.validators.sample.adapt.kappa{1},...
            self.validators.sample.adapt.kappa{2})
         self.params.sample.adapt.kappa = val;
      end
            
      function set_adapt_t0(self,val)
         validateattributes(val,self.validators.sample.adapt.t0{1},...
            self.validators.sample.adapt.t0{2})
         self.params.sample.adapt.t0 = val;
      end
      
      function set_adapt_init_buffer(self,val)
         validateattributes(val,self.validators.sample.adapt.init_buffer{1},...
            self.validators.sample.adapt.init_buffer{2})
         self.params.sample.adapt.init_buffer = val;
      end
      
      function set_adapt_term_buffer(self,val)
         validateattributes(val,self.validators.sample.adapt.term_buffer{1},...
            self.validators.sample.adapt.term_buffer{2})
         self.params.sample.adapt.term_buffer = val;
      end
      
      function set_adapt_window(self,val)
         validateattributes(val,self.validators.sample.adapt.window{1},...
            self.validators.sample.adapt.window{2})
         self.params.sample.adapt.window = val;
      end
      
      function set_hmc_metric(self,val)
         assert(any(strcmp(self.validators.sample.hmc.metric,val)),...
            'StanModel:set_hmc_metric:InputFormat','Invalid value for hmc_metric');
         self.params.sample.hmc.metric = val;
      end
      
      function set_hmc_stepsize(self,val)
         validateattributes(val,self.validators.sample.hmc.stepsize{1},...
            self.validators.sample.hmc.stepsize{2})
         self.params.sample.hmc.stepsize = val;
      end
      
      function set_hmc_stepsize_jitter(self,val)
         validateattributes(val,self.validators.sample.hmc.stepsize_jitter{1},...
            self.validators.sample.hmc.stepsize_jitter{2})
         self.params.sample.hmc.stepsize_jitter = val;
      end

      function set_nuts_max_depth(self,val)
         validateattributes(val,self.validators.sample.hmc.nuts.max_depth{1},...
            self.validators.sample.hmc.nuts.max_depth{2})
         self.params.sample.hmc.nuts.max_depth = val;
      end

      function update_model(self,flag,arg)
      % Model must exist with extension .stan, but compiling
      % requires passing the name without extension
      %
      % in stan object, model is defined by three attributes,
      %   1) a name
      %   2) a file on disk (or url)
      %   3) code
      % 1) does not include the .stan extension, and should always match the 
      % name of the file (2, sans extension). 3) is always read directly from
      % 2). This means, when either 1) or 2) change, we have to update 2) and 
      % 1), respectively.
      % Changing the model_name
      %    write a new file matching model_name (check overwrite)
      % Changing the file
      %    set file, model_name, model_home
      % Changing the code
      %    write a new file matching model_name (check overwrite)

         switch lower(flag)
            case {'model_name'}
               [~,name,ext] = fileparts(arg);
               if isempty(self.model_code)
                  % no code, model not defined
                  self.model_name_ = name;
               else
                  % have code
                  self.model_name_ = name;
                  self.update_model('write',self.model_code);
               end
            case {'file'}
               if isempty(arg)
                  self.file_ = '';
                  self.model_name_ = '';
                  self.model_home = '';
               else
                  [path,name,ext] = fileparts(arg);
                  if isempty(path)
                     path = pwd;
                  end
                  if ~strcmp(ext,'.stan')
                     if exist(fullfile(path,[name '.stan']))
                        ext = '.stan';
                     else
                        error('StanModel:update_model:InputFormat',...
                           'File defining Stan modelmust include .stan extension');
                     end
                  end
                  self.file_ = [name ext];
                  self.model_name_ = name;
                  self.model_home = path;
               end
            case {'model_code'}
               % model name exists (default anon)
               % model home exists
               if ~isempty(arg)
                  self.update_model('write',arg);
               end
            case {'write'}
               if isempty(self.model_home)
                  self.model_home = self.working_dir;
               end
               
               fname = self.model_path;
               mstan.assert_fresh_target(fname,true);
               if ~java.io.File(fname).createNewFile()
                  error('StanModel:staleTarget','Model target already exists. Choose a new name.');
               end
               mstan.write_lines(fname,arg);
               self.update_model('file',fname);
            otherwise
               error('');
         end
      end
   end
end
