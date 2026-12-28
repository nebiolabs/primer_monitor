# frozen_string_literal: true

xml.instruct!
xml.urlset(xmlns: 'http://www.sitemaps.org/schemas/sitemap/0.9') do
  [root_url, about_url, history_url].each { |url| xml.url { xml.loc(url) } }

  # Individual lineage pages are left out: there are thousands, and each runs heavy queries that crawlers would trigger
  @organisms.each do |organism|
    [organism_url(organism), organism_lineage_variants_url(organism), organism_primer_sets_url(organism),
     organism_lineages_url(organism)].each { |url| xml.url { xml.loc(url) } }
  end

  @primer_sets.each do |primer_set|
    xml.url do
      xml.loc(primer_set_url(primer_set))
      xml.lastmod(primer_set.updated_at.iso8601)
    end
  end
end
