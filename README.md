# Writeups

Short, self-contained writeups.

---

## Writeups

None published yet.

---

## Layout

One folder per writeup topic. Each folder holds the writeup alongside the assets it references, so a writeup stays portable:

```text
<topic>/
├── README.md  # the writeup
└── figures/   # images referenced by README.md
```

Every `README.md` opens with the frontmatter:

```yaml
---
title: <title>
date_created: <YYYY-MM-DD>
date_updated: <YYYY-MM-DD>
draft: <bool>
---
```

`draft: true` keeps a piece unpublished, so syncing incomplete work between machines does not publish it.
