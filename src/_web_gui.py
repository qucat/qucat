import html
import json
import os
import uuid

# jscircuit: a browser-based circuit editor producing netlists in the
# same format as qucat's native tkinter GUI (see qucat.GUI).
# https://github.com/qucat/jscircuit
JSCIRCUIT_URL = "https://qucat.github.io/jscircuit/app/jscircuit.html"


def web_gui(filename=None, width=700, height=500, url=None):
    r'''Opens a browser-based circuit editor inside a Jupyter notebook cell.

    This is an alternative to :class:`qucat.GUI` for situations where the
    native tkinter interface is unavailable or impractical, for example
    when working on a remote server or inside JupyterHub. It embeds
    `jscircuit <https://github.com/qucat/jscircuit>`_, a browser-based
    circuit editor, together with a small text editor used to save the
    resulting netlist to a file.

    Parameters
    ----------
    filename:   string, optional
                Path to the file the netlist will be saved to. If the
                file already exists, its contents are loaded into the
                text editor, and the circuit is also loaded into the
                jscircuit editor itself. If not given, the file name
                can instead be typed into the text editor once the
                cell has been run.
    width:      int, optional
                Width in pixels of the jscircuit editor (default 700).
                The editor can also be resized by dragging its
                bottom-right corner.
    height:     int, optional
                Height in pixels of the jscircuit editor (default 500).
    url:        string, optional
                The jscircuit editor to embed. By default, the version
                hosted at https://qucat.github.io/jscircuit is used.
                This can be the URL of another (for example locally served)
                version, or the path to a local, self-contained jscircuit
                HTML file, as produced by ``npm run build:standalone`` in
                the jscircuit repository (``dist/jscircuit.html``), which
                is embedded in the notebook and requires no server.
                This is useful to try out a development version of jscircuit.

    Returns
    -------
    None

    Notes
    -----

    This function does not return a :class:`qucat.Qcircuit`: since the
    circuit is drawn in the browser, the netlist only becomes available
    once the user has saved it, which happens after this function
    returns. The typical workflow is thus split over two cells:

    1. Call ``qucat.web_gui(filename)`` in one cell, draw the circuit in
       the jscircuit editor, copy the resulting netlist, paste it into
       the text box below the editor, then click "Save".
    2. In a later cell, load the saved netlist with
       ``circuit = qucat.GUI(filename, edit=False)``.

    Loading an existing netlist into the jscircuit editor relies on
    jscircuit only accepting such requests from a same-origin,
    ``localhost``, or ``*.github.io`` parent page (a restriction of
    jscircuit itself, for security). This holds for a notebook running
    on your own machine, but on a remote JupyterHub reached through a
    different domain, the circuit will not auto-load: the netlist is
    still pre-filled in the text box below the editor, from where it
    can be pasted into jscircuit manually (Ctrl+V). This restriction does
    not apply to a local jscircuit file passed as ``url``.

    Requires the optional ``ipywidgets`` dependency, install it with
    ``pip install ipywidgets`` or ``pip install qucat[notebook]``.
    '''
    try:
        import ipywidgets as widgets
        from IPython.display import display, HTML
    except ImportError as e:
        raise ImportError(
            "qucat.web_gui requires the 'ipywidgets' package, which is "
            "not installed.\nInstall it with:\n\n"
            "    pip install ipywidgets\n\n"
            "or install qucat with the 'notebook' extra:\n\n"
            "    pip install qucat[notebook]"
        ) from e

    # Disable the native drag-to-resize handle on the textarea, it is
    # redundant with the resize handle of the jscircuit editor below.
    display(HTML("<style>textarea { resize: none !important; }</style>"))

    initial_text = ""
    if filename is not None and os.path.isfile(filename):
        with open(filename, "r", encoding="utf-8") as f:
            initial_text = f.read()

    container_id = "qucat-web-gui-%s" % uuid.uuid4().hex

    # Choose how jscircuit is embedded: from a URL (iframe src), or from
    # a local self-contained HTML file (iframe srcdoc)
    if url is None:
        url = JSCIRCUIT_URL
    is_local_file = not url.startswith(("http://", "https://"))
    if is_local_file:
        path = os.path.expanduser(url)
        if not os.path.isfile(path):
            raise FileNotFoundError(
                "No jscircuit HTML file found at '%s'. To build one, run "
                "'npm run build:standalone' in the jscircuit repository." % path)
        with open(path, "r", encoding="utf-8") as f:
            jscircuit_html = f.read()
        if 'src="./static/' in jscircuit_html:
            raise ValueError(
                "'%s' is not a self-contained jscircuit file (it loads its "
                "scripts from ./static/). Build one with "
                "'npm run build:standalone' in the jscircuit repository, "
                "or serve the 'dist' folder and pass its URL instead." % path)
        iframe_source = 'srcdoc="%s"' % html.escape(jscircuit_html, quote=True)
    else:
        iframe_source = 'src="%s"' % html.escape(url, quote=True)

    # jscircuit posts {type: 'appReady'} to its parent window once loaded,
    # and after that accepts {type: 'loadCircuit', netlist: <string>} to
    # populate the editor. We instead trigger on the iframe's own 'load'
    # event, which only fires after jscircuit's script has run (and has
    # already sent 'appReady'), so the app is guaranteed to
    # be ready to receive the netlist by then.
    #
    # A srcdoc iframe shares the origin of the notebook, but reports its
    # own origin as "null", so jscircuit would reject a posted message
    # (it only accepts messages from its own origin or trusted domains).
    # Since the notebook has direct access to a same-origin iframe, the
    # message event is instead dispatched directly in the iframe's window.
    autoload_script = ""
    if initial_text:
        # Escape "</" so the embedded JSON can't prematurely close the
        # surrounding <script> tag if the netlist ever contained it.
        netlist_json = json.dumps(initial_text).replace("</", "<\\/")
        if is_local_file:
            send = ('var w = iframe.contentWindow;\n'
                    '                w.dispatchEvent(new w.MessageEvent("message", {\n'
                    '                    data: {type: "loadCircuit", netlist: %s},\n'
                    '                    origin: w.location.origin, source: window}));' % netlist_json)
        else:
            send = ('iframe.contentWindow.postMessage(\n'
                    '                    {type: "loadCircuit", netlist: %s}, "*");' % netlist_json)
        autoload_script = '''
        <script>
        (function() {
            var iframe = document.getElementById("%s").querySelector("iframe");
            iframe.addEventListener("load", function() {
                %s
            });
        })();
        </script>
        ''' % (container_id, send)

    display(HTML('''
    <div id="{container_id}" style="
        resize: both;
        overflow: hidden;
        width: {width}px;
        height: {height}px;
        min-width: 200px;
        min-height: 150px;
        border: 1px solid #ccc;
        box-sizing: border-box;
    ">
      <iframe
        {iframe_source}
        allow="clipboard-write; clipboard-read"
        width="100%" height="100%"
        style="border: none; display: block;">
      </iframe>
    </div>
    {autoload_script}
    '''.format(container_id=container_id, width=width, height=height,
               iframe_source=iframe_source, autoload_script=autoload_script)))

    text_area = widgets.Textarea(
        value=initial_text,
        placeholder="Paste the netlist copied from jscircuit here...",
        layout=widgets.Layout(width="500px", height="200px"),
    )

    filename_input = widgets.Text(
        value=filename or "",
        placeholder="e.g. netlist.txt",
        description="File name:",
        layout=widgets.Layout(width="300px"),
    )

    save_button = widgets.Button(
        description="Save",
        button_style="primary",
        icon="save",
    )

    status_label = widgets.Label(value="")

    def on_save_clicked(b):
        fname = filename_input.value.strip()
        content = text_area.value

        if not fname:
            status_label.value = "Please enter a file name."
            return

        try:
            directory = os.path.dirname(fname)
            if directory:
                os.makedirs(directory, exist_ok=True)
            with open(fname, "w", encoding="utf-8") as f:
                f.write(content)
            status_label.value = "Saved to '%s' (%d chars)" % (fname, len(content))
        except Exception as e:
            status_label.value = "Error: %s" % e

    save_button.on_click(on_save_clicked)

    ui = widgets.VBox([
        widgets.Label("Netlist"),
        text_area,
        widgets.HBox([filename_input, save_button]),
        status_label,
    ])

    display(ui)
