<!--
Template of the explorer's privacy notice (Datenschutzerklärung). Copy it to privacy.md in
this folder ON THE SERVER, replace every [BRACKETED] part, and delete this comment. privacy.md
is gitignored: it holds the controller's address. compose.yaml mounts this folder into the
explorer, whose Privacy page shows privacy.md (EXPLORER_PRIVACY_FILE).

It describes the server as deploy/ sets it up: Caddy without access logs, Matomo on the same
server fed by analytics.py, the PDBe proxy for the 3D viewer, accounts in users.json. Change it
when that changes. Not legal advice: have it checked if in doubt.
-->

# Privacy notice

Last updated: [DATE]

## Who is responsible

The controller for the processing of personal data on this website (LinktotheVast explorer,
https://[EXPLORER DOMAIN]) within the meaning of the EU General Data Protection Regulation
(GDPR) is:

[NAME]\
[STREET AND NUMBER]\
[POSTCODE AND CITY], Germany\
Email: [EMAIL]

## Hosting

This website runs on a server rented from Hetzner Online GmbH, Industriestr. 25, 91710
Gunzenhausen, Germany, in a data centre in [Germany / Finland]. Hetzner processes data on
our behalf under a data processing agreement (Art. 28 GDPR) and has no access to its
content for its own purposes.

## Visiting the website

To deliver the pages, the server necessarily processes your IP address together with the
time and the requested content (Art. 6 (1) (f) GDPR: our legitimate interest in providing
the website securely). **The web server does not write access logs**; the data are not
stored beyond the request, apart from the usage statistics described below.

All program code, fonts and the 3D viewer are delivered by this server. The website loads
nothing from other providers' servers and does not use content delivery networks.

## Cookies

The website sets no cookies for tracking or advertising. The underlying software
(Streamlit) may set a technically necessary cookie that protects against cross-site request
forgery (`_streamlit_xsrf`) for the duration of the session. Such cookies need no consent
(§ 25 (2) no. 2 TDDDG).

## Usage statistics (Matomo)

To learn how the explorer is used and improve it, we count page views with Matomo, an
open-source analytics software that runs **on this server**. The data are not passed to
third parties. Nothing is stored in your browser for this purpose; the explorer reports to
Matomo from the server.

Processed are: your IP address, shortened by two bytes before it is stored (e.g.
192.168.xxx.xxx), so that it no longer identifies you; the pages viewed and the time; a
random identifier that is newly created for every browser tab and every reload; the type
and version of your browser and operating system and your preferred language; and, if you
are logged in, your user name, together with logins and logouts.

Legal basis is Art. 6 (1) (f) GDPR (our legitimate interest in knowing how the service is
used, e.g. to improve it and to report its use to funders and in publications). The raw
data are deleted after [NUMBER] months; only aggregated statistics are kept.

You can object at any time: switch the statistics off at the bottom of this page (for the
current session), or turn on "Do Not Track" or "Global Privacy Control" in your browser,
which this website respects for every visit.

## User accounts

Some data (from PDBbind, whose licence does not allow redistribution) are shown only to
registered users. For an account we store the user name and the password as a salted
cryptographic hash (scrypt); the password itself is not stored. Failed login attempts are
counted in the server's memory for 15 minutes to block password guessing, and not stored.
Legal basis is Art. 6 (1) (b) GDPR (providing the access you asked for). The account is
deleted when access ends or on request.

## 3D structures

The 3D view on the PDB entry page shows structures from the Protein Data Bank in Europe
(PDBe, EMBL-EBI, Hinxton, United Kingdom). **This server** fetches the files from PDBe; your
IP address, cookies and browser details are not passed on, so PDBe only sees our server.

## Links to other websites

The explorer links to other websites, e.g. RCSB PDB, PDBe, UniProt, ChEMBL, BindingDB and
publishers (DOI). Data are only transmitted to them when you follow such a link; their own
privacy policies then apply.

## Your rights

You have the right to access your personal data (Art. 15 GDPR), to rectification
(Art. 16), erasure (Art. 17), restriction of processing (Art. 18), data portability
(Art. 20), and to **object** to processing based on Art. 6 (1) (f) (Art. 21). Write to the
address above.

You also have the right to lodge a complaint with a data protection supervisory authority,
for example the one responsible for us: [NAME AND ADDRESS OF THE STATE DATA PROTECTION
AUTHORITY].
