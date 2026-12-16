# frozen_string_literal: true

require 'active_support'
require 'active_support/test_case'
require 'minitest/autorun'
require 'open3'
require 'tmpdir'
require 'fileutils'

# Runs lib/download_ncbi_virus.sh against a fake `datasets` on PATH. Deliberately does not load the
# Rails test helper: no database is needed.
class DownloadNcbiVirusTest < ActiveSupport::TestCase
  SCRIPT = File.expand_path('../../lib/download_ncbi_virus.sh', __dir__)

  # Fake datasets: each call consumes the next behaviour from $FAKE_DIR/plan, then keeps repeating the last one.
  FAKE_DATASETS = <<~BASH
    #!/usr/bin/env bash
    echo x >> "$FAKE_DIR/calls"
    n=$(wc -l < "$FAKE_DIR/calls")
    total=$(wc -l < "$FAKE_DIR/plan")
    (( n > total )) && n=$total
    behaviour=$(sed -n "${n}p" "$FAKE_DIR/plan")
    while [[ $# -gt 0 ]]; do [[ $1 == --filename ]] && out=$2; shift; done
    case $behaviour in
      good)    echo data > "$FAKE_DIR/payload" && zip -q -j "$out" "$FAKE_DIR/payload"; exit 0 ;;
      garbage) echo "not a zip" > "$out"; exit 0 ;;
      badzip)  echo "Error: Internal error (invalid zip archive). Please try again" >&2; exit 1 ;;
      hang)    sleep 30 ;;
      other)   echo "Error: taxon not found" >&2; exit 3 ;;
    esac
  BASH

  def run_script(*plan, attempts: 3)
    Dir.mktmpdir do |dir|
      bin = File.join(dir, 'bin')
      FileUtils.mkdir_p(bin)
      File.write(File.join(bin, 'datasets'), FAKE_DATASETS)
      FileUtils.chmod(0o755, File.join(bin, 'datasets'))
      File.write(File.join(dir, 'plan'), plan.join("\n") << "\n")
      env = { 'PATH' => "#{bin}:#{ENV.fetch('PATH')}", 'FAKE_DIR' => dir, 'TMPDIR' => dir,
              'NCBI_DOWNLOAD_ATTEMPTS' => attempts.to_s, 'NCBI_DOWNLOAD_BACKOFF' => '0',
              'NCBI_DOWNLOAD_TIMEOUT' => '1' }
      out_zip = File.join(dir, 'tmp.zip')
      _out, err, status = Open3.capture3(env, SCRIPT, '208893', out_zip)
      calls = File.exist?(File.join(dir, 'calls')) ? File.readlines(File.join(dir, 'calls')).size : 0
      yield status.exitstatus, err, calls, File.exist?(out_zip)
    end
  end

  def test_success_on_first_attempt
    run_script('good') do |code, _err, calls, zip_present|
      assert_equal 0, code
      assert_equal 1, calls
      assert zip_present
    end
  end

  def test_retries_truncated_zip_then_succeeds
    run_script('badzip', 'badzip', 'good') do |code, err, calls, zip_present|
      assert_equal 0, code
      assert_equal 3, calls
      assert_includes err, 'truncated zip'
      assert zip_present
    end
  end

  def test_persistent_truncated_zip_exits_tempfail_with_specific_message
    run_script('badzip') do |code, err, calls, zip_present|
      assert_equal 75, code
      assert_equal 3, calls
      assert_includes err, 'NCBI-side problem'
      assert_not zip_present
    end
  end

  def test_clean_exit_with_corrupt_archive_is_treated_as_ncbi_failure
    run_script('garbage') do |code, err, _calls, zip_present|
      assert_equal 75, code
      assert_includes err, 'integrity check'
      assert_not zip_present
    end
  end

  def test_timeout_is_an_ncbi_side_failure
    run_script('hang', attempts: 2) do |code, err, calls, _zip_present|
      assert_equal 75, code
      assert_equal 2, calls
      assert_includes err, 'no result after 1'
    end
  end

  def test_other_errors_keep_their_exit_status
    run_script('other') do |code, err, _calls, _zip_present|
      assert_equal 3, code
      assert_not_includes err, 'NCBI-side problem'
    end
  end
end
