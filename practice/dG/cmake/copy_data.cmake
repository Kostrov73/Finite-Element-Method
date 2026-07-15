# cmake/copy_data.cmake
if(EXISTS ${SOURCE_DIR})
    message(STATUS "Copying contents of ${SOURCE_DIR} to ${DEST_DIR}")
    file(COPY ${SOURCE_DIR}/ DESTINATION ${DEST_DIR})
else()
    message(STATUS "Source data directory not found, creating empty ${DEST_DIR}")
    file(MAKE_DIRECTORY ${DEST_DIR})
endif()