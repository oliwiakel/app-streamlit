import streamlit as st
import pickle
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import os
import glob
import numpy as np 
import io
import webbrowser
import gdown
import plotly.express as px
import plotly.graph_objects as go
import matplotlib.pyplot as plt
import seaborn as sns
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import Draw
from IPython.display import display
    
st.set_page_config(layout="wide")
@st.cache_data
@st.cache_data(ttl=1, show_spinner=False)
@st.cache_data(show_spinner=False)
def load_my_data():

    filename_0 = "Baza_ALD_Ready.pkl" 
    file_id0 = '1YnFY7iy1M1mTTKMTbLSfs5BmgUSXDKvS'


    def download_file(file_id, output_name):
        url = f'https://drive.google.com/uc?id={file_id}'
        
        if os.path.exists(output_name):
            os.remove(output_name)
        try:
            # 
            gdown.download(url, output_name, quiet=False)
        except Exception as e:
            st.error(f"Błąd pobierania {output_name}: {e}")

        
    with st.spinner('Synchronizacja z Google Drive...'):
        download_file(file_id0, filename_0)
    try:
        data_0 = pd.read_pickle(filename_0)
        return data_0
    except Exception as e:
        st.error(f"Błąd wczytywania pkl: {e}")
        return pd.DataFrame(), pd.DataFrame()

# Wywołanie danych
df= load_my_data()

#%%---------------------------------------------------------------------------------------Title--------------------------------------------------------------------------------------------------------------------------------
DESKRYPTORY = ["Hal", "MolWt", "HAC", "HA_MolWt", "ASA", "Val", "ASF"]
KOLUMNY_OPISOWE = ["Akceptor_mod", "Akceptor_podst", "Donor", "Donor_mod",
                   "Donor_podst", "Linker_mod", "Linker_podst"]

df = df.reset_index(drop=True)

st.title("Biblioteka ALD: baza i rozkład deskryptorów")

# ---------------- Pierwsza warstwa: tabela + podgląd cząsteczki
col1, col2 = st.columns([5, 5])

with col1:
    st.subheader("Baza danych")
    widok = df.drop(columns=["Mol", "FP"], errors="ignore")
    st.dataframe(widok, height=590, use_container_width=True)

with col2:
    st.subheader("Podgląd cząsteczki")
    idx = st.slider("Wybierz numer cząsteczki", 0, len(df) - 1, 0, 1)
    wiersz = df.iloc[idx]
    st.write(wiersz["Nazwy"])

    m_2d = Chem.RemoveHs(Chem.Mol(wiersz["Mol"]))
    AllChem.Compute2DCoords(m_2d)
    img = Draw.MolToImage(m_2d, size=(500, 1000))
    img = img.rotate(90, expand=True)
    st.image(img, use_container_width=True)

    st.write(wiersz[DESKRYPTORY])

# ---------------- Druga warstwa: rozkład deskryptorów
st.divider()
st.subheader("Rozkład deskryptorów")

c1, c2, c3 = st.columns(3)
with c1:
    deskryptor = st.selectbox("Deskryptor", DESKRYPTORY, index=1)
with c2:
    kolor = st.selectbox("Koloruj według", ["(brak)"] + KOLUMNY_OPISOWE, index=0)
with c3:
    nbins = st.slider("Liczba przedziałów", 10, 100, 40)

fig = px.histogram(df, x=deskryptor, nbins=nbins, marginal="box",
                   color=None if kolor == "(brak)" else kolor)
st.plotly_chart(fig, use_container_width=True)

# ---------------- Trzecia warstwa: zależność dwóch deskryptorów
st.subheader("Zależność między deskryptorami")
c4, c5 = st.columns(2)
with c4:
    x_col = st.selectbox("Oś X", DESKRYPTORY, index=4)
with c5:
    y_col = st.selectbox("Oś Y", DESKRYPTORY, index=3)
    
# ---------------- Czwarta warstwa: macierz korelacji
st.divider()
st.subheader("Macierz korelacji deskryptorów")

kolumny_korelacji = ["MolWt", "HAC", "HA_MolWt", "Hal", "ASF", "ASA", "Val"]
metoda = st.selectbox("Metoda korelacji", ["pearson", "spearman", "kendall"], index=0)

corr = df[kolumny_korelacji].dropna().corr(method=metoda)

sns.set_theme(style="white", context="talk")
fig3, ax = plt.subplots(figsize=(8.5, 7.2))
sns.heatmap(corr, annot=True, fmt=".2f", cmap="coolwarm",
            vmin=-1, vmax=1, square=True, ax=ax)
ax.set_title(f"Korelacja ({metoda})", weight="bold")
plt.tight_layout()
st.pyplot(fig3)

fig2 = px.scatter(df, x=x_col, y=y_col, hover_name="Nazwy", opacity=0.6)
st.plotly_chart(fig2, use_container_width=True)
st.write("Korelacja Pearsona:", round(df[[x_col, y_col]].corr().iloc[0, 1], 3))
