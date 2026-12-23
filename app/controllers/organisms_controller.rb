# frozen_string_literal: true

class OrganismsController < ApplicationController
  load_and_authorize_resource
  before_action :set_organism, only: %i[show edit update destroy]

  # GET /organisms
  # GET /organisms.json
  def index
    @organisms = Organism.includes(:organism_taxa).all
  end

  # GET /organisms/1
  # GET /organisms/1.json
  def show
    @organism = Organism.find_by!(slug: params.expect(:slug))

    @config, @primer_sets = @organism.primer_sets_config

    variants_url = URI("#{@config[:data_server]}/#{@config[:organism_slug]}/lineage_variants/all.bed")

    begin
      response = Net::HTTP.get_response(URI(variants_url))
      @config[:variants_exist] = (response.code == '200')
    rescue StandardError
      @config[:variants_exist] = false
    end
  end

  # GET /organisms/new
  def new
    @organism = Organism.new
  end

  # GET /organisms/1/edit
  def edit; end

  # POST /organisms
  # POST /organisms.json
  def create
    @organism = Organism.new(organism_params)

    respond_to do |format|
      if @organism.save
        format.html { redirect_to @organism, notice: 'Organism was successfully created.' }
        format.json { render :show, status: :created, location: @organism }
      else
        format.html { render :new, status: :unprocessable_content }
        format.json { render json: @organism.errors, status: :unprocessable_content }
      end
    end
  end

  # PATCH/PUT /organisms/1
  # PATCH/PUT /organisms/1.json
  def update
    respond_to do |format|
      if @organism.update(organism_params)
        format.html { redirect_to @organism, notice: 'Organism was successfully updated.' }
        format.json { render :show, status: :ok, location: @organism }
      else
        format.html { render :edit, status: :unprocessable_content }
        format.json { render json: @organism.errors, status: :unprocessable_content }
      end
    end
  end

  # DELETE /organisms/1
  # DELETE /organisms/1.json
  def destroy
    @organism.destroy
    respond_to do |format|
      format.html { redirect_to organisms_url, notice: 'Organism was successfully destroyed.' }
      format.json { head :no_content }
    end
  end

  private

  def set_organism
    @organism = Organism.find_by!(slug: params.expect(:slug))
  end

  def organism_params
    params.expect(organism: %i[name alias slug])
  end
end
