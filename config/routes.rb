# frozen_string_literal: true

Rails.application.routes.draw do
  # Health check for load balancers and uptime monitors: 200 if the app boots, 500 otherwise
  get 'up' => 'rails/health#show', as: :rails_health_check

  devise_for :users, controllers: {
    sessions: 'users/sessions',
    registrations: 'users/registrations',
    confirmations: 'users/confirmations',
    unlocks: 'users/unlocks',
    passwords: 'users/passwords',
    omniauth_callbacks: 'users/omniauth_callbacks'
  }
  devise_scope :user do
    post 'users/password_reset', to: 'users/registrations#send_password_reset', as: :user_password_reset
  end

  root 'welcome#index'
  get 'about', to: 'about#show'
  get 'history', to: 'history#show'
  get 'sitemap.xml', to: 'sitemaps#show', as: :sitemap, format: false, defaults: { format: 'xml' }
  get 'sitemap.xml.gz', to: redirect('/sitemap.xml'), format: false # the address search engines were given before

  # hardcoded legacy redirect
  get 'lineages', to: 'lineages#index'

  # slugs are lowercase, but outside links build them from the organism's name (/organisms/SARS-CoV-2/...)
  get 'organisms/:slug(/*rest)', format: false, constraints: { slug: %r{[^/]*[A-Z][^/]*} },
                                 to: redirect { |_params, request|
                                   request.fullpath.sub(%r{\A/organisms/[^/?]+}, &:downcase)
                                 }

  resources :organisms, param: :slug do
    resources :lineage_variants, only: [:index] do
      get :variant_overlaps, on: :collection
    end
    resources :lineages, only: :index
    # External lineage callers choose the names, so we can't use the standard resource route.
    get 'lineages/*name', to: 'lineages#show', as: :lineage, format: false, defaults: { format: 'html' }
    get 'lineage_primer_track', to: 'lineages#primer_track', as: :lineage_primer_track
    resources :primer_sets, only: [:index]
    resources :variant_positions, only: :show, param: :coordinate, constraints: { coordinate: /\d+/ }
  end

  resources :oligos
  # accounts are created by signing up (Devise) or with Google/Microsoft, so admins only list, edit and delete
  resources :users, except: %i[new create]
  resources :primer_set_subscriptions, only: %i[create destroy]
  # admin dashboard of notification emails sent to users
  resources :notifications, only: %i[index show]
  resources :primer_sets, only: %i[new show create destroy update edit] do
    # an administrator's approve or reject decision (PrimerSets::ReviewsController)
    resource :review, only: :update, module: :primer_sets
  end
end
