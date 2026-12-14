The calculator-group export probe on Apple looks symbols up with
dlsym on the main executable and does not dlclose that image.
dlclose of the handle from dlopen of the main program unmapped it.
Library behaviour is unchanged.
