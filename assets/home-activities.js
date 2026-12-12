/* Pick one locally optimised album photo. Full albums remain linked below. */
(function () {
  'use strict';
  var figure = document.getElementById('home-activity');
  var template = document.getElementById('home-activity-albums');
  if (!figure || !template) return;
  var caption = figure.querySelector('[data-activity-caption]');
  if (!caption) return;
  var albums = Array.from(template.content.children).filter(function (a) { return a.querySelector('picture'); });
  if (!albums.length) return;
  function choose(items) { return items[Math.floor(Math.random() * items.length)]; }
  var album = choose(albums);
  var photo = choose(Array.from(album.querySelectorAll('picture'))).cloneNode(true);
  figure.insertBefore(photo, figure.firstChild);
  caption.textContent = (album.dataset.title || '') + (album.dataset.date ? ' · ' + album.dataset.date : '');
})();
