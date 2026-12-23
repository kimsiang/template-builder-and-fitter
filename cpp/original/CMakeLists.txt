art_make( MODULE_LIBRARIES
          artg4_util
          art_Framework_Services_Optional_TFileService_service
          gm2calo_pulsefinder_templateFitApplier
        )

install_headers()
#add_subdirectory( template_builder )
add_subdirectory( template_fitter )
add_subdirectory(templateFitApplier)
