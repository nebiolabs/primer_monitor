# frozen_string_literal: true

require 'test_helper'

# Airbrake should not report requests that only a scanner or crawler would send (config/initializers/airbrake.rb)
class AirbrakeFiltersTest < ActionDispatch::IntegrationTest
  STRUTS_PROBE = "%{#context['com.opensymphony.xwork2.dispatcher.HttpServletResponse'].addHeader('X-Tenable',1)}"

  test 'refuses malformed MIME type headers without reporting them' do
    %w[Content-Type Accept].each do |header|
      notice = notice_from { get '/', headers: { header => STRUTS_PROBE } }

      assert_response :not_acceptable, header
      assert_kind_of Mime::Type::InvalidMimeType, notice.stash[:exception], header
      assert_predicate filtered(notice), :ignored?, header
    end
  end

  test 'refuses formats a page does not have without reporting them' do
    ActiveRecord::Base.connection.execute('REFRESH MATERIALIZED VIEW lineage_info')

    %w[application/json text/plain].each do |type|
      notice = notice_from { get organism_lineages_url(organisms(:sars_cov2).slug), headers: { 'Accept' => type } }

      assert_response :not_acceptable, type
      assert_instance_of ActionController::UnknownFormat, notice.stash[:exception], type
      assert_predicate filtered(notice), :ignored?, type
    end
  end

  test 'answers 404 for a missing record without reporting it' do
    [nil, 'https://example.org/links'].each do |referer|
      notice = notice_from { get mangled_lineage_url, headers: { 'Referer' => referer }.compact }

      assert_response :not_found
      assert_kind_of ActiveRecord::RecordNotFound, notice.stash[:exception]
      assert_predicate filtered(notice), :ignored?, referer.inspect
    end
  end

  test 'still reports a missing record that this site links to' do
    notice = notice_from { get mangled_lineage_url, headers: { 'Referer' => root_url } }

    assert_response :not_found
    assert_not_predicate filtered(notice), :ignored?
  end

  test 'still reports other errors' do
    missing_template = ActionController::MissingExactTemplate.new('no template', LineagesController, 'index')

    # a missing record outside a web request, such as in a job, is a bug
    [RuntimeError.new('broken'), missing_template, ActiveRecord::RecordNotFound.new('gone')].each do |error|
      assert_not_predicate filtered(Airbrake.build_notice(error)), :ignored?, error.class.name
    end
  end

  private

  # a lineage page's address with a timestamp stuck to it, as crawlers have requested
  def mangled_lineage_url
    organism_lineage_url(organisms(:sars_cov2).slug, 'BA.5.11,1713974862')
  end

  # the notice that the block's request sends to Airbrake
  def notice_from
    notice = nil
    Airbrake.stubs(:notify).with { |reported| notice = reported }
    yield
    notice
  end

  # runs the configured filters, which Airbrake skips in the test environment
  def filtered(notice)
    Airbrake.notice_notifier.instance_variable_get(:@filter_chain).refine(notice)
    notice
  end
end
