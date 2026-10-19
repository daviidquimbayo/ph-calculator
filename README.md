# pH Calculator

Calculates the pH of aqueous solutions at 25 °C.

- Strong acids and bases (including water autoionization for very dilute solutions).
- Weak acids and bases from their Ka / Kb (exact quadratic solution, no approximations).
- Buffers using the Henderson–Hasselbalch equation.

## Usage

```bash
pip install -r requirements.txt
python main.py strong-acid 0.01
python main.py weak-acid 0.1 --k 1.8e-5        # acetic acid
python main.py weak-base 0.1 --k 1.8e-5        # ammonia
python main.py buffer 4.76 0.1 0.2             # pKa, [HA], [A-]
pytest
```
