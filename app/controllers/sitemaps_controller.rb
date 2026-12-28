# frozen_string_literal: true

# Lists the public pages for search engines. Built from the database on request, so it can't go stale.
class SitemapsController < ApplicationController
  skip_authorization_check

  def show
    @organisms = Organism.where(public: true).order(:id)
    # only the primer sets that a visitor who isn't signed in can open
    @primer_sets = PrimerSet.accessible_by(Ability.new(nil)).where(organism: @organisms).order(:id)
  end
end
