## R 4.4.0 Package Install Script
# This script installs R packages from the pre-approved SRS package repository
# into our local project folder

# Function ---------------------------------------------------------------------

load_packages <- function(install_location,
                          repo_location,
                          package_list){
  
  # Check which packages need to be installed
  packages_to_install <- package_list[!(package_list %in% dir(install_location))]
  
  if(length(packages_to_install)==0){
    warning("All packages are already available, no packages will be installed")
  } else {
    cat(paste("New packages to be installed: \n", paste(packages_to_install, collapse = ", ")))
  }
  
  # Install packages
  options(install.packages.check.source = "no")
  if(length(packages_to_install)>0){
    install.packages(packages_to_install,
                     lib=install_location, 
                     repos = paste0("file:///", repo_location),
                     type = "binary")
  }
  
}