# frozen_string_literal: true

# config valid for current version and patch releases of Capistrano
lock '~> 3.15'

set :application, 'primer-monitor'
set :ssh_options, { forward_agent: true }
set :repo_url, 'git@github.com:bwlang/primer_monitor.git'
set :puma_service_name, 'puma'

set :whenever_roles, [:app]

# only migrate if there are migrations pending
set :conditionally_migrate, true

# Avoid recompiling all the assets on every deploy
# from https://coderwall.com/p/aridag/only-precompile-assets-when-necessary-rails-4-capistrano-3
# set the locations that we will look for changed assets to determine whether to precompile
set :assets_dependencies, %w[app/assets app/javascript lib/assets vendor/assets vendor/javascript Gemfile.lock
                             config/routes.rb config/importmap.rb config/initializers/dartsass.rb]

set :backend_deploy_to, -> { fetch(:backend_deploy_path) }

set :whenever_identifier, -> { "#{fetch(:application)}_#{fetch(:stage)}" }

# clear the previous precompile task
Rake::Task['deploy:assets:precompile'].clear_actions
class PrecompileRequired < StandardError
end

# Default branch is :master
ask :branch, `git rev-parse --abbrev-ref HEAD`.chomp

append :linked_files, 'config/database.yml', 'config/master.key', '.env'

append :linked_dirs,  'log', 'tmp/pids', 'tmp/cache', 'tmp/sockets', 'public/system'

set :keep_releases, 10

# The backend's schedule is systemd timers on hpc-g (service-config: nixos/hosts/hpc-g/jobs.nix).
desc 'Deploy primer-monitor backend'
task :backend do
  invoke 'backend:git'
  invoke 'backend:bundle'
end

# Capistrano task namespaces are long by nature
namespace :backend do # rubocop:disable Metrics/BlockLength
  desc 'Pull backend code from git'
  task :git do
    on roles(:backend) do
      within fetch(:backend_deploy_to) do
        # --force discards edits to tracked files so a hand-patched checkout can't block the deploy; untracked
        # files (datasets, reports, pipeline output) are kept. Host-specific bundler settings belong in
        # .bundle/config (e.g. force_ruby_platform on hpc-g), not in Gemfile edits. SGE compute nodes (Rocky 8,
        # glibc 2.28) use HOME=/data/primer-monitor with their own rbenv, so rubies and gems used by Nextflow
        # tasks must be built there via qsub (rubies: service-config's build_cluster_ruby.sh with
        # RBENV_ROOT=/data/primer-monitor/.rbenv), and /data/primer-monitor/.bundle/config needs
        # force_ruby_platform and build.pg=--with-pg-config=/usr/pgsql-13/bin/pg_config.
        execute("cd #{fetch(:backend_deploy_path)}/release && git fetch --tags origin && " \
                "git checkout --force -B '#{fetch(:branch)}' 'origin/#{fetch(:branch)}'")
        # creates a new symlink, overwriting any existing one
        execute("ln -sf #{fetch(:backend_deploy_path)}/release #{fetch(:backend_deploy_path)}/current")
        execute("ln -sf #{fetch(:backend_deploy_path)}/shared/datasets #{fetch(:backend_deploy_path)}/current/datasets")
        execute("ln -sf #{fetch(:backend_deploy_path)}/shared/.env #{fetch(:backend_deploy_path)}/current/.env")
      end
    end
  end

  desc 'Install the pinned ruby and gems'
  task :bundle do
    # hpc-g runs upload.rb (load_to_db in summarize_variants.nf) with its own rbenv. Installs the ruby in
    # .ruby-version if missing, updating ruby-build to know it. On NixOS, builds run in rbbuild, which gives
    # them a regular Linux layout (service-config: nixos/hosts/hpc-g/ruby.nix).
    on roles(:backend) do
      build = 'R=$HOME/.rbenv; V=$(cat .ruby-version); ' \
              '[ -d "$R/versions/$V" ] || { git -C "$R/plugins/ruby-build" pull -q && "$R/bin/rbenv" install "$V"; } && ' \
              '"$R/bin/rbenv" exec bundle install'
      execute("cd #{fetch(:backend_deploy_to)}/current && " \
              "if command -v rbbuild >/dev/null; then rbbuild -c '#{build}'; else bash -c '#{build}'; fi")
    end
    # The cluster host shares HOME=/data/primer-monitor and its rbenv with the SGE nodes. Run bundle install on
    # a node so native extensions link against the nodes' glibc (2.28) rather than the submit host's.
    # -sync y blocks until the job ends and returns its exit status, so a failed install fails the deploy.
    # The nodes lack patch and git, which nokogiri's source build needs; pixi exec supplies them.
    on roles(:cluster) do
      execute(:qsub, '-sync y -b y -j y -N bundle_install',
              "-o #{fetch(:backend_deploy_to)}/bundle_install.log",
              "bash -lc 'cd #{fetch(:backend_deploy_to)}/current && " \
              "$HOME/.pixi/bin/pixi exec --spec patch --spec git -- bundle install'")
      # Fail the deploy if any extension in the shared rbenv still needs a newer glibc than the nodes have.
      execute("bash -lc 'cd #{fetch(:backend_deploy_to)}/current && bin/check_glibc_compat 2.28'")
    end
  end
end

# Capistrano task namespaces are long by nature
namespace :deploy do # rubocop:disable Metrics/BlockLength
  desc 'Install the locked aligner environment (lib/alignment/pixi.toml) into the release'
  task :setup_pixi do
    on roles(:app) do
      within release_path do
        # --frozen installs exactly what pixi.lock says; packages come from pixi's cache after the first deploy
        execute("source #{shared_path}/.env && \"${PIXI_BIN_PATH:+$PIXI_BIN_PATH/}pixi\" install --frozen " \
                "--manifest-path #{release_path}/lib/alignment/pixi.toml")
        # fail the deploy, not a later primer set upload, when a tool update_primers.sh calls is missing
        execute("source #{shared_path}/.env && \"${PIXI_BIN_PATH:+$PIXI_BIN_PATH/}pixi\" run --frozen " \
                "--manifest-path #{release_path}/lib/alignment/pixi.toml " \
                "bash -c 'command -v psql bowtie2 samtools bedtools'")
      end
    end
  end

  desc 'Seed application'
  task :seed do
    on roles(:app) do
      with rails_env: fetch(:rails_env) do
        within release_path do
          execute :rake, 'db:seed'
        end
      end
    end
  end

  desc 'Restart application services'
  task :restart_services do
    on roles(:app), in: :groups, limit: 3, wait: 10 do
      within release_path do
        execute 'mkdir -p tmp/sockets'
        puma_pid = capture("systemctl show #{fetch(:puma_service_name)} --property=MainPID --value").strip
        if puma_pid && puma_pid != '0'
          # Hot restart: re-execs puma in place, picks up new code via `current` symlink.
          # No sudo needed; keeps the socket open so downtime is just the Rails boot time.
          execute "kill -SIGUSR2 #{puma_pid}"
        else
          execute "sudo /bin/systemctl restart #{fetch(:puma_service_name)}"
        end
      end
    end
  end

  after 'deploy:published', :clear_cache do
    on roles(:app), in: :groups, limit: 3, wait: 10 do
      with rails_env: fetch(:rails_env) do
        within release_path do
          execute :rake, 'tmp:cache:clear'
        end
      end
    end
  end

  namespace :assets do
    desc 'Precompile assets'
    task :precompile do
      on roles(fetch(:assets_roles)) do
        within release_path do
          with rails_env: fetch(:rails_env) do
            # find the most recent release
            latest_release = capture(:ls, '-xr', releases_path).split[1]

            # precompile if this is the first deploy
            raise PrecompileRequired unless latest_release

            latest_release_path = releases_path.join(latest_release)

            # precompile if the previous deploy failed to finish precompiling
            unless test(:test, '-d', latest_release_path.join('public', fetch(:assets_prefix)))
              raise(PrecompileRequired)
            end

            fetch(:assets_dependencies).each do |dep|
              # test is false if there is a diff; -q keeps file contents out of the log, and builds/ holds
              # generated CSS that is never in a fresh checkout
              unless test(:diff, '-Nqr', '--exclude=builds', release_path.join(dep), latest_release_path.join(dep))
                raise(PrecompileRequired)
              end
            end

            # public/assets is a linked dir shared between releases, so the compiled assets are already in place
            info('Skipping asset precompile, no asset diff found')
          rescue PrecompileRequired
            execute(:rake, 'assets:precompile')
          end
        end
      end
    end
  end

  namespace :symlink do
    desc 'Link ref and defaults into igvstatic data'
    task :link_igvstatic do
      on roles :app do
        within release_path do
          execute <<~BASH
            for dir in #{release_path}/igvstatic/*; do \
              pushd $dir && \
              ln -sf #{shared_path}/igvstatic/$(basename "$dir")/* . && \
              popd
            done
          BASH
        end
      end
    end

    after :linked_files, :link_igvstatic
  end

  desc 'Prime the app with a request so the first real user hit is not slow'
  task :warmup do
    on roles(:app) do
      socket = "#{shared_path}/tmp/sockets/puma.sock"
      wait_for_puma = "until curl -sf --unix-socket #{socket} http://localhost/ -o /dev/null; do sleep 1; done"
      execute "timeout 60 bash -c '#{wait_for_puma}' || true"
    end
  end

  # install before the release goes live so the running app never sees a missing environment
  after 'deploy:updated', 'deploy:setup_pixi'
  after 'deploy:published', 'deploy:restart_services'
  after 'deploy:restart_services', 'deploy:warmup'
  # after 'deploy:restart_services', 'deploy:seed'
  after 'deploy:restart_services', 'backend'
end
