"""Italicize displayed gene symbols without changing scientific data keys."""
import re
from matplotlib.text import Text

def italicize_genes(fig):
    for text in fig.findobj(Text):
        parts=re.split(r'(\$[^$]*\$)',text.get_text())
        for i in range(0,len(parts),2):
            parts[i]=re.sub(r'\b(PIK3CA|PPIA)\b',lambda m:r'$\it{'+m.group(1)+'}$',parts[i])
        text.set_text(''.join(parts))
