"""Serve web/ locally for development: python serve.py [port]  (default 8137, localhost only).

Python's http.server takes MIME types from the OS registry, which on some Windows machines maps
.mjs to text/plain; browsers refuse to load ES modules served that way, so set it explicitly.
"""
import functools
import http.server
import pathlib
import sys

port = int(sys.argv[1]) if len(sys.argv) > 1 else 8137
root = pathlib.Path(__file__).resolve().parent


class Handler(http.server.SimpleHTTPRequestHandler):
    extensions_map = {**http.server.SimpleHTTPRequestHandler.extensions_map,
                      '.mjs': 'text/javascript', '.js': 'text/javascript', '.json': 'application/json'}

    def end_headers(self):
        self.send_header('Cache-Control', 'no-store')   # development server: always serve the current files
        super().end_headers()


http.server.ThreadingHTTPServer(('127.0.0.1', port), functools.partial(Handler, directory=str(root))).serve_forever()
