# frozen_string_literal: true

require 'test_helper'

# Vulnerability scanners send exploit strings as MIME types. Airbrake should not report them.
class InvalidMimeTypeTest < ActionDispatch::IntegrationTest
  STRUTS_PROBE = "%{#context['com.opensymphony.xwork2.dispatcher.HttpServletResponse'].addHeader('X-Tenable',1)}"

  test 'refuses malformed MIME type headers without reporting them' do
    %w[Content-Type Accept].each do |header|
      notice = nil
      Airbrake.stubs(:notify).with { |reported| notice = reported }

      get '/', headers: { header => STRUTS_PROBE }

      assert_response :not_acceptable, header
      assert_kind_of Mime::Type::InvalidMimeType, notice.stash[:exception], header
      assert_predicate filtered(notice), :ignored?, header
    end
  end

  test 'still reports other errors' do
    assert_not_predicate filtered(Airbrake.build_notice(RuntimeError.new('broken'))), :ignored?
  end

  private

  # runs the configured filters, which Airbrake skips in the test environment
  def filtered(notice)
    Airbrake.notice_notifier.instance_variable_get(:@filter_chain).refine(notice)
    notice
  end
end
