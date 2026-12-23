# frozen_string_literal: true

class Organism < ApplicationRecord
  has_many :blast_hits, dependent: :destroy
  has_many :primer_sets, dependent: :destroy
  has_many :organism_taxa, dependent: :destroy
  has_many :lineage_variant_primer_overlaps, dependent: :destroy

  # routes redirect any slug with capitals to its lowercase form, so a capitalized slug could never be reached
  validates :slug, format: { without: /[A-Z]/, message: 'must be lowercase' }

  def to_s
    name
  end

  def to_param
    slug
  end

  def full_name
    name + (self.alias.blank? ? '' : " (#{self.alias})")
  end

  # what the igv.js pages need to find this organism's reference and tracks on the data server
  def igv_config
    {
      data_server: ENV.fetch('IGV_DATA_SERVER', nil),
      organism_slug: slug,
      organism_name: name,
      reference_accession: organism_taxa.first&.reference_accession
    }
  end

  def primer_sets_config
    config = igv_config

    tracks_url = URI("#{config[:data_server]}/#{config[:organism_slug]}/config/tracks.json")

    begin
      primer_sets = JSON.parse(Net::HTTP.get(tracks_url)).invert
    rescue JSON::ParserError, Errno::ECONNREFUSED, Errno::ENOENT, SocketError, Net::OpenTimeout, Net::ReadTimeout
      primer_sets = {}
    end

    [config, primer_sets]
  end

  def recent_lineage_frequencies(days: 30)
    most_recent = LineageInfo.where(organism_id: id).maximum(:last_seen)
    return {} unless most_recent

    LineageInfo
      .where(organism_id: id)
      .where(last_seen: (most_recent - days)..)
      .pluck(:name, :times_seen)
      .to_h
  end

  def grouped_lineage_frequencies(lineage_sets, days: 30)
    individual_frequencies = recent_lineage_frequencies(days:)

    lineage_sets.keys.to_h do |key|
      prefix = "#{key}."
      total = individual_frequencies
              .filter { |name, _| name == key || name.start_with?(prefix) }
              .sum { |_, count| count }
      [key, total]
    end
  end

  def lineage_variants_data(data_server, organism_slug)
    tracks_req = HTTParty.get("#{data_server}/#{organism_slug}/config/tracks.json")
    defaults_req = HTTParty.get("#{data_server}/#{organism_slug}/defaults.json")
    lineages_req = HTTParty.get("#{data_server}/#{organism_slug}/config/lineage_sets.json")

    return { data_fetched: false } unless tracks_req.code == 200 && defaults_req.code == 200 && lineages_req.code == 200

    process_lineage_variants_data tracks_req.body, defaults_req.body, lineages_req.body
  rescue Errno::ECONNREFUSED, Errno::ENOENT, SocketError, Net::OpenTimeout, Net::ReadTimeout,
         OpenSSL::SSL::SSLError, HTTParty::Error, JSON::ParserError
    { data_fetched: false }
  end

  def process_lineage_variants_data(tracks_json, defaults_json, lineages_json)
    primer_sets = JSON.parse(tracks_json)

    defaults_parsed = JSON.parse(defaults_json)
    default_tracks = defaults_parsed['tracks']
    default_lineage = defaults_parsed['lineage']

    lineage_sets = JSON.parse(lineages_json)

    { data_fetched: true, primer_sets:, default_tracks:, lineage_sets:,
      default_lineage: }
  end
end
