# frozen_string_literal: true

require 'test_helper'

# ApplicationController refuses access the same way on every page, whatever format is asked for
class AccessDeniedTest < ActionDispatch::IntegrationTest
  PAGES = %w[/users /notifications /oligos /organisms /organisms/new /primer_sets/new].freeze

  test 'refuses any format other than a web page with 403' do
    PAGES.product(%w[sql csv lst json js xml txt]).each do |page, extension|
      get "#{page}.#{extension}"

      assert_response :forbidden, "#{page}.#{extension}"
      assert_empty response.body
    end
  end

  test 'refuses clients that accept anything with 403' do
    get '/users', headers: { 'Accept' => '*/*' }

    assert_response :forbidden
  end

  test 'sends signed-out visitors to the login page' do
    PAGES.each do |page|
      get page

      assert_redirected_to new_user_session_path, page
    end
  end

  test 'refuses signed-in users without permission' do
    sign_in users(:one)

    get '/users.sql'

    assert_response :forbidden

    get '/users'

    assert_redirected_to root_url
  end
end
