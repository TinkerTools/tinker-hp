"""Sphinx extension for the Tinker-HP manual.

- ``availability.yaml`` holds, for each feature, its CPU/GPU availability,
  notes and the papers to cite. It drives:
  - the ``{avail}`` role (CPU/GPU badges),
  - the ``{feature-matrix}`` directive (table of all features),
  - the ``{citing}`` directive (the "please cite" box of a feature).
- The ``thp`` domain holds the keywords: the ``{keyword}`` directive defines
  one in context, the ``{kw}`` role links to it and the ``{keyword-index}``
  directive lists all of them.
- Pages whose front matter says ``status: draft`` get a banner, and are left
  out of the build when it runs with ``-t release``.

Inconsistencies (unknown or unused availability ids, keywords without type or
default, draft metadata missing) are warnings, so ``-W`` makes them errors.
"""

from pathlib import Path

import yaml
from docutils import nodes
from docutils.parsers.rst import directives
from sphinx import addnodes
from sphinx.directives import ObjectDescription
from sphinx.domains import Domain, ObjType
from sphinx.roles import XRefRole
from sphinx.util import logging
from sphinx.util.docutils import SphinxDirective, SphinxRole
from sphinx.util.nodes import make_refnode

logger = logging.getLogger(__name__)

AVAILABILITY_FILE = "availability.yaml"
PLATFORMS = ("cpu", "gpu")
STATUSES = ("draft", "reviewed")
# pages of these parts must name an owner and a review status
OWNED_PARTS = ("potential/", "methods/")


# ---------------------------------------------------------------- availability


def load_availability(app):
    path = Path(app.srcdir) / AVAILABILITY_FILE
    with open(path) as f:
        data = yaml.safe_load(f) or {}
    for fid, entry in data.items():
        for key in ("title",) + PLATFORMS:
            if key not in entry:
                logger.warning(f"{AVAILABILITY_FILE}: '{fid}' has no '{key}'",
                               type="thp")
        for platform in PLATFORMS:
            if entry.get(platform) not in (True, False, "partial"):
                logger.warning(f"{AVAILABILITY_FILE}: '{fid}': {platform} must be "
                               f"yes, no or partial", type="thp")
            if entry.get(platform) == "partial" and not entry.get("note"):
                logger.warning(f"{AVAILABILITY_FILE}: '{fid}' is partial on "
                               f"{platform} but has no note", type="thp")
    app.env.thp_availability = data


def availability(env, fid, location):
    """Entry of ``fid``, recording that the current document uses it."""
    entry = env.thp_availability.get(fid)
    if entry is None:
        logger.warning(f"unknown availability id '{fid}'", location=location,
                       type="thp")
        return None
    env.get_domain("thp").data["avail_used"].setdefault(fid, set()).add(env.docname)
    return entry


def badges(entry):
    """Inline CPU/GPU badges; unavailable platforms are greyed out."""
    container = nodes.inline(classes=["thpbadges"])
    for platform in PLATFORMS:
        state = entry.get(platform)
        label = platform.upper()
        classes = ["thpbadge"]
        if state is False:
            classes.append("thpno")
        elif state == "partial":
            classes.append("thppartial")
            label += " (partial)"
        container += nodes.inline(label, label, classes=classes)
        container += nodes.Text(" ")
    return container


class AvailRole(SphinxRole):
    def run(self):
        entry = availability(self.env, self.text.strip(), self.get_location())
        if entry is None:
            return [], []
        return [badges(entry)], []


class FeatureMatrix(SphinxDirective):
    """Table of every feature of availability.yaml."""

    def run(self):
        def cell(text):
            return nodes.entry("", nodes.paragraph(text=text))

        def state(value):
            return {True: "yes", False: "no", "partial": "partial"}.get(value, "?")

        headers = ("Feature", "CPU", "GPU", "Notes")
        table = nodes.table(classes=["thpmatrix", "colwidths-given"])
        group = nodes.tgroup(cols=len(headers))
        table += group
        for width in (30, 8, 8, 54):
            group += nodes.colspec(colwidth=width)
        head = nodes.thead()
        row = nodes.row()
        for h in headers:
            row += cell(h)
        head += row
        group += head
        body = nodes.tbody()
        for fid, entry in self.env.thp_availability.items():
            row = nodes.row()
            row += cell(entry.get("title", fid))
            row += cell(state(entry.get("cpu")))
            row += cell(state(entry.get("gpu")))
            row += cell(entry.get("note", ""))
            body += row
        group += body
        return [table]


class Citing(SphinxDirective):
    """'Please cite' box of a feature, from its ``cite`` list."""

    required_arguments = 1

    def run(self):
        entry = availability(self.env, self.arguments[0], self.get_location())
        if entry is None:
            return []
        keys = entry.get("cite") or []
        if not keys:
            logger.warning(f"'{self.arguments[0]}' has no 'cite' list",
                           location=self.get_location(), type="thp")
            return []
        box = nodes.admonition(classes=["thpciting", "tip"])
        box += nodes.title(text="Citing")
        box += self.parse_text_to_nodes(
            f"If you use this feature, please cite {{cite:p}}`{','.join(keys)}`.")
        return [box]


# --------------------------------------------------------------------- keywords


class KeywordDirective(ObjectDescription):
    """A keyword of the key file, defined once where it is explained."""

    has_content = True
    required_arguments = 1
    option_spec = {
        "type": directives.unchanged_required,
        "default": directives.unchanged_required,
        "units": directives.unchanged,
        "avail": directives.unchanged_required,
    }

    def handle_signature(self, sig, signode):
        name = sig.strip().upper()
        signode += addnodes.desc_name(name, name)
        fid = self.options.get("avail")
        entry = availability(self.env, fid, self.get_location()) if fid else None
        if entry is not None:
            signode += nodes.Text("  ")
            signode += badges(entry)
        return name

    def add_target_and_index(self, name, sig, signode):
        node_id = "kw-" + name.lower()
        signode["ids"].append(node_id)
        for option in ("type", "default", "avail"):
            if option not in self.options:
                logger.warning(f"keyword {name} has no :{option}:",
                               location=self.get_location(), type="thp")
        self.env.get_domain("thp").note_keyword(name, node_id, self.options,
                                                self.get_location())
        self.indexnode["entries"].append(
            ("single", f"{name} (keyword)", node_id, "", None))

    def transform_content(self, content_node):
        # one line: "Type: real · Default: 7.0 · Units: Å"
        line = nodes.paragraph(classes=["thpkwfields"])
        for option, label in (("type", "Type"), ("default", "Default"),
                              ("units", "Units")):
            if option in self.options:
                if len(line):
                    line += nodes.Text("  ·  ")
                line += nodes.strong(text=f"{label}: ")
                line += nodes.Text(self.options[option])
        content_node.insert(0, line)


class KeywordIndexNode(nodes.General, nodes.Element):
    """Replaced by the keyword table once every document is read."""


class KeywordIndex(SphinxDirective):
    def run(self):
        return [KeywordIndexNode()]


class ThpDomain(Domain):
    name = "thp"
    label = "Tinker-HP"
    object_types = {"keyword": ObjType("keyword", "kw")}
    directives = {"keyword": KeywordDirective}
    roles = {"kw": XRefRole()}
    # keywords: name -> dict(docname, node_id, type, default, units, avail)
    # avail_used: availability id -> set of docnames using it
    initial_data = {"keywords": {}, "avail_used": {}}

    def note_keyword(self, name, node_id, options, location):
        keywords = self.data["keywords"]
        if name in keywords:
            other = keywords[name]["docname"]
            logger.warning(f"keyword {name} already defined in {other}",
                           location=location, type="thp")
            return
        keywords[name] = dict(docname=self.env.docname, node_id=node_id,
                              **{k: options.get(k, "") for k in
                                 ("type", "default", "units", "avail")})

    def clear_doc(self, docname):
        keywords = self.data["keywords"]
        for name in [n for n, kw in keywords.items() if kw["docname"] == docname]:
            del keywords[name]
        for docnames in self.data["avail_used"].values():
            docnames.discard(docname)

    def merge_domaindata(self, docnames, otherdata):
        for name, kw in otherdata["keywords"].items():
            if kw["docname"] in docnames:
                self.data["keywords"][name] = kw
        for fid, used in otherdata["avail_used"].items():
            self.data["avail_used"].setdefault(fid, set()).update(used & set(docnames))

    def resolve_xref(self, env, fromdocname, builder, typ, target, node, contnode):
        kw = self.data["keywords"].get(target.strip().upper())
        if kw is None:
            return None
        return make_refnode(builder, fromdocname, kw["docname"], kw["node_id"],
                            contnode, kw["node_id"])

    def resolve_any_xref(self, env, fromdocname, builder, target, node, contnode):
        ref = self.resolve_xref(env, fromdocname, builder, "kw", target, node, contnode)
        return [("thp:kw", ref)] if ref is not None else []

    def get_objects(self):
        for name, kw in self.data["keywords"].items():
            yield name, name, "keyword", kw["docname"], kw["node_id"], 1


def process_keyword_index(app, doctree, fromdocname):
    env = app.env
    keywords = env.get_domain("thp").data["keywords"]
    for node in doctree.findall(KeywordIndexNode):
        headers = ("Keyword", "Type", "Default", "Availability")
        table = nodes.table(classes=["thpkeywords", "colwidths-given"])
        group = nodes.tgroup(cols=len(headers))
        table += group
        for width in (30, 20, 20, 30):
            group += nodes.colspec(colwidth=width)
        head = nodes.thead()
        row = nodes.row()
        for h in headers:
            row += nodes.entry("", nodes.paragraph(text=h))
        head += row
        group += head
        body = nodes.tbody()
        for name in sorted(keywords):
            kw = keywords[name]
            row = nodes.row()
            link = make_refnode(app.builder, fromdocname, kw["docname"], kw["node_id"],
                                nodes.literal(name, name))
            row += nodes.entry("", nodes.paragraph("", "", link))
            row += nodes.entry("", nodes.paragraph(text=kw["type"]))
            row += nodes.entry("", nodes.paragraph(text=kw["default"]))
            entry = env.thp_availability.get(kw["avail"])
            cell = nodes.paragraph()
            if entry is not None:
                cell += badges(entry)
            row += nodes.entry("", cell)
            body += row
        group += body
        node.replace_self(table)


# ------------------------------------------------------------------ draft pages


def front_matter(path):
    text = path.read_text(encoding="utf-8")
    if not text.startswith("---\n"):
        return {}
    end = text.find("\n---", 4)
    return yaml.safe_load(text[4:end]) or {} if end > 0 else {}


def exclude_drafts(app, config):
    """In release builds (-t release), draft pages are not built at all."""
    if not app.tags.has("release"):
        return
    srcdir = Path(app.srcdir)
    for path in sorted(srcdir.rglob("*.md")):
        if front_matter(path).get("status") == "draft":
            config.exclude_patterns.append(str(path.relative_to(srcdir)))
    # the toctrees still list the drafts; the non-release build checks them
    config.suppress_warnings.append("toc.not_readable")


def check_page_metadata(app, doctree):
    docname = app.env.docname
    meta = app.env.metadata.get(docname, {})
    owned = docname.startswith(OWNED_PARTS) and not docname.endswith("index")
    status = meta.get("status")
    if owned:
        for key in ("owner", "status"):
            if key not in meta:
                logger.warning(f"page has no '{key}' in its front matter",
                               location=docname, type="thp")
    if status is not None and status not in STATUSES:
        logger.warning(f"status must be one of {', '.join(STATUSES)}",
                       location=docname, type="thp")
    if status == "draft":
        banner = nodes.warning(classes=["thpdraft"])
        banner += nodes.paragraph(text="Draft: this page has not yet been "
                                       "reviewed against the code.")
        section = next(iter(doctree.findall(nodes.section)), None)
        if section is not None:
            section.insert(1, banner)


def check_availability_used(app, env):
    # a release build leaves out the drafts, which may be the only users
    if app.tags.has("release"):
        return
    used = env.get_domain("thp").data["avail_used"]
    for fid in env.thp_availability:
        if not used.get(fid):
            logger.warning(f"{AVAILABILITY_FILE}: '{fid}' is not used by any page",
                           type="thp")


# -------------------------------------------------------------------- setup


def setup(app):
    app.connect("config-inited", exclude_drafts)
    app.connect("builder-inited", lambda app: load_availability(app))
    app.connect("doctree-read", check_page_metadata)
    app.connect("env-check-consistency", check_availability_used)
    app.connect("doctree-resolved", process_keyword_index)
    app.add_domain(ThpDomain)
    app.add_role("avail", AvailRole())
    app.add_directive("feature-matrix", FeatureMatrix)
    app.add_directive("citing", Citing)
    app.add_directive("keyword-index", KeywordIndex)
    app.add_node(KeywordIndexNode)
    return {"version": "0.1", "env_version": 1,
            "parallel_read_safe": True, "parallel_write_safe": True}
