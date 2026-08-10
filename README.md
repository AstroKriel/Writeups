# Writeups

Short, self-contained writeups on isolated technical topics.

---

## Layout

One folder per writeup, named as the slug it publishes under. Each folder holds the piece as `index.md` alongside the assets it references, so a writeup stays portable if the rendering layer changes.

```text
<slug>/
├── index.md  # the writeup: frontmatter, then prose
└── figures/  # images referenced by index.md
```

Every `index.md` opens with frontmatter:

```yaml
---
title: <title>
date: <YYYY-MM-DD>
summary: <one sentence>
tags: [<tag>, <tag>]
draft: <bool>
---
```

Slugs carry no date prefix and drafts carry no separate directory: a piece is unpublished while `draft: true` and published when that flips. Without this, promoting a draft moves the file, and a moved file is a broken URL for anyone who linked to it.

This repo holds markdown only. Rendering belongs to a separate site repo that reads this one, which keeps the writeups readable on their own and independent of whichever static site generator is in use.

---

## Writeups

None published yet.
