`rgpot_mdi_server_start` and `serve_mdi` keep the MDI Library loaded. They unloaded it on return, and with the library that pymdi builds for Python 3.14 the calling thread then crashed when it ended.
