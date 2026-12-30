# frozen_string_literal: true

require 'test_helper'

class LineagesControllerTest < ActionDispatch::IntegrationTest
  setup do
    @organism = organisms(:sars_cov2)
    taxon = organism_taxa(:sars_cov_2_taxon)
    primer_sets(:one).update!(status: 'complete')
    @lineage = Lineage.create!(name: 'XFG.CTRL', organism: @organism)
    call = LineageCall.create!(taxon: 'XFG_CTRL_ACC', lineage: @lineage)
    12.times do |i|
      record = FastaRecord.create!(strain: "ctrl/#{i}", organism_taxon_id: taxon.id, lineage_call: call,
                                   detailed_geo_location: detailed_geo_locations(:darwin), date_collected: Date.current)
      VariantSite.create!(fasta_record_id: record.id, organism_taxon_id: taxon.id, ref: nil,
                          ref_start: 110, ref_end: 111, variant_type: 'X', variant: 'T')
    end
    ActiveRecord::Base.connection.execute('REFRESH MATERIALIZED VIEW lineage_info')
  end

  test 'the lineage page shows where the lineage is seen and its primer sets' do
    get organism_lineage_url(organism_slug: @organism.slug, name: @lineage.name)

    assert_response :success
    assert_select 'div#lineage_map[data-points*="Australia"]'
    assert_select 'tr.is-clickable[data-map-point="Australia"]'
    assert_select 'p#lineage_config', text: /primer_set_tracks/
    assert_select 'td', text: primer_sets(:one).name
  end

  test 'the lineage page renders for a lineage missing from the lineage_info view' do
    lineage = Lineage.create!(name: 'XFG.NEW', organism: @organism)

    get organism_lineage_url(organism_slug: @organism.slug, name: lineage.name)

    assert_response :success
    assert_select 'p', text: 'Sequences seen: N/A'
  end

  test 'any name a lineage can have forms a working link' do
    ['B.1.1.7', 'H5N1-2.3', 'GII.4 Sydney', 'A/B', '..A/.b', 'J.2+', 'x?y=1&z#2', '50%', '%2F', 'ü', 'new', 'B.1.json',
     "O'Neil", '"><b>', 'a;b', 'A\\B', ' A ', "A\nB"].each do |name|
      lineage = Lineage.create!(name:, organism: @organism)
      get organism_lineage_url(@organism, lineage.name)

      assert_response :success, "#{name.inspect} at #{request.fullpath}"
      assert_equal lineage, @controller.view_assigns['lineage']
    end
  end

  test 'redirects a capitalized organism slug to the lowercase one' do
    get "/organisms/SARS-CoV-2/lineages/#{@lineage.name}?days=30"

    assert_redirected_to "/organisms/sars-cov-2/lineages/#{@lineage.name}?days=30"
    assert_response :moved_permanently
  end

  test 'redirects a capitalized slug on the organism page itself' do
    get '/organisms/SARS-CoV-2'

    assert_redirected_to '/organisms/sars-cov-2'
  end

  test 'returns 404 for an unknown lineage' do
    get organism_lineage_url(organism_slug: @organism.slug, name: 'NO.SUCH.LINEAGE')

    assert_response :not_found
  end

  test 'returns 404 for an unknown organism' do
    get organism_lineage_url(organism_slug: 'no-such-organism', name: @lineage.name)

    assert_response :not_found
  end

  test 'returns 404 for a lineage of another organism' do
    other = Organism.create!(name: 'Other virus', slug: 'other-virus')

    get organism_lineage_url(organism_slug: other.slug, name: @lineage.name)

    assert_response :not_found
  end

  test 'serves a primer set as a BED track' do
    get organism_lineage_primer_track_url(organism_slug: @organism.slug, lineage: @lineage.name,
                                          set: primer_sets(:one).id, format: :text)

    assert_response :success
    assert_includes response.body, '95'
  end

  test 'returns 404 for an unknown primer set' do
    get organism_lineage_primer_track_url(organism_slug: @organism.slug, lineage: @lineage.name, set: 0,
                                          format: :text)

    assert_response :not_found
  end

  test 'refuses a primer track without a usable lineage' do
    Airbrake.expects(:notify).never

    [{ days: 90 }, { lineage: '' }, { lineage: ['XFG.CTRL'] }].each do |query|
      get organism_lineage_primer_track_url(organism_slug: @organism.slug, format: :text, **query)

      assert_response :bad_request, query.inspect
    end
  end
end
