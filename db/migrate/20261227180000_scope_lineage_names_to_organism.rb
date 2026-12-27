# frozen_string_literal: true

# Lineage names were unique across all organisms, so a name used by two organisms (RSV and SARS-CoV-2 both have an A.1)
# had one lineage, owned by whichever organism was imported first. The other organism's sequences were counted under
# the wrong organism, and its links to that lineage led nowhere. Names are now unique within an organism.
#
# This also gives each affected organism its own lineage and moves its calls there. The lineage_info view keeps the
# old counts until its next nightly refresh. Run REFRESH MATERIALIZED VIEW lineage_info after deploying to fix it
# sooner.
class ScopeLineageNamesToOrganism < ActiveRecord::Migration[8.1]
  def up
    add_index :lineages, %i[organism_id name], unique: true
    remove_index :lineages, name: 'index_lineages_on_name'

    collect_misfiled_calls
    create_missing_lineages
    move_misfiled_calls
  end

  def down
    raise ActiveRecord::IrreversibleMigration, 'organisms may now share lineage names'
  end

  private

  # calls, current or pending, whose lineage belongs to a different organism than their sequence
  def collect_misfiled_calls
    execute <<~SQL.squish
      CREATE TEMP TABLE misfiled_calls ON COMMIT DROP AS
      SELECT lineage_calls.id AS call_id, lineages.name, organism_taxa.organism_id, lineage_callers.name AS caller_name
      FROM (
        SELECT lineage_call_id AS call_id, organism_taxon_id FROM fasta_records WHERE lineage_call_id IS NOT NULL
        UNION ALL
        SELECT pending_lineage_call_id, organism_taxon_id FROM fasta_records WHERE pending_lineage_call_id IS NOT NULL
      ) sequence_calls
      JOIN lineage_calls ON lineage_calls.id = sequence_calls.call_id
      JOIN lineages ON lineages.id = lineage_calls.lineage_id
      JOIN organism_taxa ON organism_taxa.id = sequence_calls.organism_taxon_id
      LEFT JOIN lineage_callers ON lineage_callers.id = organism_taxa.lineage_caller_id
      WHERE lineages.organism_id <> organism_taxa.organism_id
    SQL
  end

  def create_missing_lineages
    execute <<~SQL.squish
      INSERT INTO lineages (name, caller_name, organism_id, created_at, updated_at)
      SELECT name, min(caller_name), organism_id, now(), now() FROM misfiled_calls GROUP BY name, organism_id
      ON CONFLICT (organism_id, name) DO NOTHING
    SQL
  end

  def move_misfiled_calls
    execute <<~SQL.squish
      UPDATE lineage_calls SET lineage_id = lineages.id, updated_at = now()
      FROM misfiled_calls
      JOIN lineages ON lineages.organism_id = misfiled_calls.organism_id AND lineages.name = misfiled_calls.name
      WHERE lineage_calls.id = misfiled_calls.call_id
    SQL
  end
end
