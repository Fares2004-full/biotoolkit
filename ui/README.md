# BioKit web UI

Run (needs only Python 3.10+, works offline):

    python ui/server.py

It opens http://127.0.0.1:8000. Use `--port 8001` if the port is busy.

- `server.py`: standard-library HTTP server that calls the `biotoolkit` functions.
- `static/`: the built React app. Commit it, so the demo laptop does not need Node.
- `web/`: React source. To change it: `cd ui/web && npm install && npm run build`.

This is an extra interface. The course's Bonus B asks for a Tkinter GUI, so this does not replace it.
