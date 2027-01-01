# Contributing

New here? You can run the prediction scripts in a few minutes. You don't need an OpenSky account, Elodin, or anything besides Python.

## 1. Get it running

You need [Git](https://git-scm.com/downloads) and [Python](https://www.python.org/downloads/) 3.10 or newer.

Fork this repo on GitHub, then in a terminal (replace `YOUR-NAME`):

```bash
git clone https://github.com/YOUR-NAME/elodin-adsb.git
cd elodin-adsb
python3 adsb/plan_compare.py sample/states_sample.csv --procedures sample/procedures_sample.json
```

On Windows, type `python` instead of `python3`.

It worked if you see this near the top:

```
102 arrival start points; 84 on a published path, 18 off-path (likely vectored by ATC)
```

Two more to try:

```bash
python3 adsb/baseline.py sample/states_sample.csv
python3 adsb/turn_baseline.py sample/states_sample.csv --types all
```

`baseline.py` warns that it found no aircraft types. That's expected with the sample.

**The sample is invented.** The planes, flights and arrival paths in `sample/` aren't real, so use them to check that your code works, never as a result. `adsb/make_sample.py` creates them.

## 2. What the scripts do

Each script guesses where a plane will be in 30 seconds, then measures how far off the guess was.

| Script | Its guess |
|---|---|
| `adsb/baseline.py` | The plane keeps flying straight |
| `adsb/turn_baseline.py` | The plane keeps turning at the same rate |
| `adsb/plan_compare.py` | The plane follows its published arrival path |
| `adsb/sim_compare.py` | A physics simulation flies it (needs Elodin) |

## 3. Pick an issue

Choose one from the [open issues](https://github.com/Tyler-Hector/elodin-adsb/issues) and comment that you're starting, so two people don't do the same work. Ask questions there too.

Some issues need more than Python:

- **Elodin:** follow [Setup in the README](README.md#setup). It has only been tested on Windows with WSL2.
- **Real flights:** make your own free OpenSky account and record with `adsb/record.py`.

## 4. Send your work

```bash
git switch -c short-name-for-your-change
# make your change, then:
git add the-files-you-changed
git commit -m "Say what you changed"
git push -u origin short-name-for-your-change
```

Open a pull request on GitHub that says:

- what you changed and why, with the issue number
- how you checked it, including the output before and after

Keep it to one issue. You can use AI tools, but be ready to explain every line yourself.

## Never commit

- `credentials.json`
- OpenSky recordings or their aircraft database (don't attach them to issues either; share your results instead)

Both are already ignored by Git if you leave them where the scripts put them.
