# HouseholderVsGivens

Fattorizzazione QR di una matrice in MATLAB con due metodi, Householder e Givens. Il repository li confronta tra loro, con `qr` di MATLAB e con la SVD, e li usa per ricostruire una superficie da 7 immagini.

`A = Q * R`, dove Q è ortogonale e R è triangolare superiore.

## Uso

Aprire la cartella in MATLAB e scrivere nella Command Window:

```matlab
A = rand(6, 5);
[Q, R] = HouseHolderQR(A);   % oppure GivensQR(A)
norm(A - Q * R)              % vicino a zero, circa 1e-15
norm(Q' * Q - eye(6))        % vicino a zero, circa 1e-15
```

Le istruzioni passo per passo sono in `Utilizzo.txt`. Due esempi di esecuzione: `hex.jpg` (Householder) e `Gex.jpg` (Givens).

## Script

| File | Cosa fa |
| --- | --- |
| `HouseHolderQR.m`, `GivensQR.m` | Le due fattorizzazioni |
| `QRPerformanceAnalysis.m` | Tempi ed errori su matrici casuali |
| `QRPerformanceAnalysis_hilbert.m` | La stessa prova su matrici di Hilbert, molto mal condizionate |
| `Test2/Test2QRvsSVD.m` | Householder, Givens, `qr` e SVD su sistemi quadrati, sovradeterminati e sottodeterminati |
| `Test3/QRvsSVD.m` | Versione precedente dello stesso confronto |
| `Test3/shape_from_shading_comparison.m` | Ricostruisce una superficie da 7 immagini con luci diverse |

`Test3/shape_from_shading_comparison.m` va eseguito dalla cartella `Test3` e richiede l'Image Processing Toolbox.

## Ricostruire una superficie

![Tre immagini, albedo e forma ricostruita](Test3/superficie.png)

Da sinistra: tre delle 7 immagini, l'albedo (quanto è chiara la superficie in ogni punto) e la forma senza l'albedo, illuminata da destra.

`Test3/data/superficie1.mat` contiene 7 immagini calcolate della stessa superficie, le direzioni delle luci L e le normali esatte N. In ogni punto si risolve `L' * x = m` con la fattorizzazione QR: la direzione di x è la normale, la sua lunghezza è l'albedo. Il disco scuro resta nell'albedo e scompare dalla forma.

Errore relativo sulle normali: circa 7e-16 sia con Householder sia con Givens. Senza dividere per l'albedo sarebbe del 22%.

Lo script cerca anche `data/conchiglia.mat`, che non è nel repository: se manca, lo salta.

## Verifica

Le formule corrette sono state ricalcolate in Python su matrici quadrate, sovradeterminate, sottodeterminate e con colonne di zeri. Gli script MATLAB non sono stati rieseguiti dopo le ultime correzioni.
