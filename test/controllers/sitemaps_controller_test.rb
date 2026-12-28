# frozen_string_literal: true

require 'test_helper'

class SitemapsControllerTest < ActionDispatch::IntegrationTest
  setup do
    @published = primer_sets(:one)
    @published.update!(status: 'complete')
    @unpublished = primer_sets(:two)
    @hidden = Organism.create!(name: 'Hidden virus', slug: 'hidden', public: false)
  end

  test 'lists public organisms and published primer sets only' do
    assert_not @unpublished.complete?
    urls = listed_urls

    assert_includes urls, organism_lineages_url(organisms(:sars_cov2))
    assert_includes urls, primer_set_url(@published)
    assert_not_includes urls, primer_set_url(@unpublished)
    assert_not_includes urls, organism_url(@hidden)
  end

  test 'a visitor can open every listed page' do
    ActiveRecord::Base.connection.execute('REFRESH MATERIALIZED VIEW lineage_info')

    listed_urls.each do |url|
      get url

      assert_response :success, url
    end
  end

  test 'redirects the old compressed sitemap' do
    get '/sitemap.xml.gz'

    assert_redirected_to '/sitemap.xml'
  end

  private

  def listed_urls
    get sitemap_url

    assert_response :success
    assert_equal 'application/xml', response.media_type
    Nokogiri::XML(response.body).remove_namespaces!.xpath('//url/loc').map(&:text)
  end
end
