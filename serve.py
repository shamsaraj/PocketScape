#!/usr/bin/env python3
"""Start PocketScape locally: python3 serve.py  (then it opens http://localhost:8765).

If PocketScape is already running on the port, it just opens the browser there.
If another program uses the port, the next free port is used."""
import errno, http.server, socketserver, os, sys, threading, urllib.request, webbrowser

PORT = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 8765
OPEN = "--no-browser" not in sys.argv
os.chdir(os.path.dirname(os.path.abspath(__file__)))


class Handler(http.server.SimpleHTTPRequestHandler):
    extensions_map = {**http.server.SimpleHTTPRequestHandler.extensions_map, ".js": "text/javascript", ".mjs": "text/javascript", ".svg": "image/svg+xml"}

    def end_headers(self):
        self.send_header("Cache-Control", "no-store")  # always serve the latest files while developing
        super().end_headers()

    def log_message(self, *args):
        pass


class Server(socketserver.ThreadingMixIn, http.server.HTTPServer):
    daemon_threads = True
    allow_reuse_address = True


def pocketscape_running(port):
    try:
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/js/version.js", timeout=1.5) as r:
            return b"PocketScape" in r.read()
    except Exception:
        return False


httpd = None
for port in range(PORT, PORT + 20):
    try:
        httpd = Server(("127.0.0.1", port), Handler)
        break
    except OSError as e:
        if e.errno != errno.EADDRINUSE:
            raise
        if pocketscape_running(port):
            url = f"http://localhost:{port}/"
            print(f"PocketScape is already running at {url} (opened it in your browser).")
            if OPEN:
                webbrowser.open(url)
            sys.exit(0)
        print(f"Port {port} is used by another program, trying {port + 1}…")
if httpd is None:
    sys.exit(f"No free port between {PORT} and {PORT + 19}.")

url = f"http://localhost:{httpd.server_address[1]}/"
print(f"PocketScape running at {url}  (close this window or press Ctrl+C to stop)")
if OPEN:
    threading.Timer(0.6, lambda: webbrowser.open(url)).start()
try:
    httpd.serve_forever()
except KeyboardInterrupt:
    pass
finally:
    httpd.server_close()
