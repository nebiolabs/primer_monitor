# frozen_string_literal: true

# This class is used to set up functionality that is common to all controllers
class ApplicationController < ActionController::Base
  check_authorization unless: :devise_controller?
  before_action :configure_permitted_parameters, if: :devise_controller?
  before_action :update_last_request_time

  rescue_from CanCan::AccessDenied do |exception|
    respond_to do |format|
      format.any { head :forbidden } # first, so clients that accept anything get it too
      format.html do
        if current_user
          redirect_to main_app.root_url, notice: exception.message
        else
          redirect_to new_user_session_path, notice: 'Please log in to gain access'
        end
      end
    end
  end

  protected

  def handle_unverified_request
    raise ActionController::InvalidAuthenticityToken
  end

  def configure_permitted_parameters
    devise_parameter_sanitizer.permit(:sign_up, keys: [:name])
    devise_parameter_sanitizer.permit(:account_update, keys: [:name])
  end

  def update_last_request_time
    # using update_attribute for performance
    # rubocop:disable-next Rails/SkipsModelValidations
    current_user&.update_attribute(:last_request_at, DateTime.now)
  end
end
